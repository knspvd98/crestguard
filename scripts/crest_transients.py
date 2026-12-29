"""Velocity-matched injection and real-event test on Stage 7 checkpoints."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import numpy as np
import pandas as pd
from shapely import LineString, points, distance, line_locate_point
from dam_stage5 import solve
from dam_stage7_sbas import apply_dry_mask
from dam_stage7_evaluate import _iter_npz_blobs
from run_sbas_2d import invert_sbas
from run_stage11_step1_variance import causal_sbas_gamma

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261226
SCORES = ["hinge", "quadratic", "M4", "M2", "M0", "speed"]


def population():
    ref = pd.read_csv(
        ROOT / "results/stage11_sbas_variance/cohort_variance_features.csv"
    )
    gids = ref.loc[ref.stratum == "geotech", "matched_group_id"]
    f = ref[ref.usable & ref.matched_group_id.isin(gids)].set_index("site")
    assert len(f) == 132 and f.case.sum() == 34
    return f


def extract(work, out):
    # Save only the dry crest time series and geometry used by the frozen profile.
    plan = json.loads(
        gzip.decompress((ROOT / "aoi/transfer/stage7/plan.json.gz").read_bytes())
    )
    ref = population()
    cache = out / "inputs"
    cache.mkdir(parents=True, exist_ok=True)
    for name, blob in _iter_npz_blobs(work / "dam_stage7_results/cohort_checkpoints"):
        site, lead = name[:-4].rsplit("_", 1)
        if site not in ref.index or lead not in ("30", "365"):
            continue
        dest = cache / name
        sha = hashlib.sha256(blob).hexdigest()
        if dest.is_file():
            with np.load(dest) as a:
                if str(a["sha"]) == sha:
                    continue
        with np.load(io.BytesIO(blob), allow_pickle=False) as z:
            row = json.loads(str(z["result"]))
            assert (row["site"], row["tag"], row["status"]) == (site, lead, "ok")
            d = z["dates"].astype("datetime64[D]")
            stop = np.datetime64(row["cutoff"])
            assert d.max() <= stop and d.min() >= stop - np.timedelta64(179, "D")
            assert stop == np.datetime64(
                ref.loc[site, "incident_date"]
            ) - np.timedelta64(int(lead), "D")
            pf = pd.DataFrame.from_records(z["profile"])
            vals = dict(
                sha=sha,
                centers=pf.center,
                spatial=(pf.differential + pf.curvature) / 2,
                gamma=causal_sbas_gamma(d, z["edges"])["gamma_comb"],
            )
            if lead == "30":
                tr = dict(z)
                sol = solve(tr, str(d.min()), str(d.max()))
                axis = LineString(plan[site]["axis"])
                xy = sol["xy"]
                pts = points(xy)
                ok = (
                    apply_dry_mask(xy, plan[site])
                    & (distance(axis, pts) <= 10)
                    & (sol["coh"] >= 0.4)
                    & np.isfinite(sol["rate"])
                )
                idx = np.flatnonzero(tr["corridor"])[ok]
                assert not (tr["ref"][idx] | tr["bg"][idx]).any()
                np.testing.assert_array_equal(sol["dates"], d)
                np.testing.assert_array_equal(sol["edges"], z["edges"])
                coord = line_locate_point(axis, pts[ok])
                delta = coord[None, :] - pf.center.to_numpy()[:, None]
                mid = (delta >= -12.5) & (delta < 12.5)
                np.testing.assert_allclose(
                    np.nanmedian(np.where(mid, sol["rate"][ok], np.nan), axis=1),
                    pf.middle,
                    atol=1e-4,
                )
                vals.update(
                    x=coord,
                    disp=sol["disp"][:, ok],
                    rate=sol["rate"][ok],
                    edges=z["edges"],
                    t=(d - stop).astype(int),
                    pairs=tr["pair_los"][:, idx],
                    dx=np.diff(np.unique(tr["pair_xy"][:, 0])).min(),
                    dy=np.diff(np.unique(tr["pair_xy"][:, 1])).min(),
                )
            np.savez_compressed(dest, **vals)
    assert all((cache / f"{s}_{l}.npz").exists() for s in ref.index for l in (30, 365))
    print("Verified input profiles", len(ref), flush=True)


def projection(x):
    design = np.column_stack((np.ones_like(x), x - x.mean()))
    return np.eye(len(x)) - design @ np.linalg.pinv(design)


def filters(t, edges, x, centers):
    # GLS in the quotient space modulo offset and steady velocity.
    g = np.eye(len(t))[edges[:, 1]] - np.eye(len(t))[edges[:, 0]]
    cov = np.eye(len(t)) + np.linalg.pinv(g.T @ g, hermitian=True)
    q = projection(t)
    precision = np.linalg.pinv(q @ cov @ q, hermitian=True, rcond=1e-10)
    h = np.stack([np.maximum(0, 1 + t / 60), (t / 180) ** 2])
    a = h @ precision
    norm = np.sqrt((a * h).sum(axis=1))
    if (norm < 1e-8).any():
        raise ValueError("No independent temporal contrast")
    a /= norm[:, None]
    w = np.exp(
        -4 * np.log(2) * ((x[None, :] - centers[:, None]) / 25) ** 2
    ) @ projection(x)
    w /= np.linalg.norm(w, axis=1, keepdims=True)
    np.testing.assert_allclose(a @ np.column_stack([np.ones_like(t), t]), 0, atol=1e-8)
    return a, w


def templates(t, x, target, delay=0):
    f = np.maximum(0, 1 + (t - delay) / 45) ** 2
    linear = (t - t[0]) * ((t - t.mean()) @ f / np.sum((t - t.mean()) ** 2))
    spatial = np.exp(-4 * np.log(2) * ((x - target) / 40) ** 2)
    return np.stack((f - f[0], linear))[:, :, None] * spatial[None, None, :]


def verify_pairs(z, twins):
    # The response of the frozen linear inversion is additive on complete edges.
    # Check both counterfactuals after adding edge differences to measured LOS.
    t = z["t"]
    i, j = z["edges"].T
    assert np.isfinite(z["pairs"]).all()
    pairs = z["pairs"][:, None, :] + 10 * (twins[:, j] - twins[:, i]).transpose(1, 0, 2)
    pairs = np.concatenate([pairs, z["pairs"][:, None, :]], axis=1)
    y, _ = invert_sbas(pairs, z["edges"], len(t), np.ones(pairs.shape[1:], bool))
    delta = (y[:, :2] - y[:, 2:]).transpose(1, 0, 2)
    np.testing.assert_allclose(delta, 10 * twins, atol=1e-4)
    slopes = (
        (t - t.mean()) @ (delta[0] - delta[1]) * 365.25 / np.sum((t - t.mean()) ** 2)
    )
    return np.max(abs(slopes))


def scan(z, b, site, inject, delay=0):
    centers, idt, idb = np.intersect1d(z["centers"], b["centers"], return_indices=True)
    x, t = z["x"], z["t"].astype(float)
    a, w = filters(t, z["edges"], x, centers)
    base = b["spatial"][idb]
    penalty = np.sqrt(2 * np.log(len(centers)))
    bins = []
    for offset in [-25, 0, 25]:
        s = x[None, :] - centers[:, None] - offset
        bins.append([np.flatnonzero(m) for m in (s >= -12.5) & (s < 12.5)])
    rng = np.random.default_rng([SEED, int(site.split("_")[1])])
    target = rng.choice(centers)
    twins = templates(t, x, target, delay)
    error = verify_pairs(z, twins) if inject else np.nan
    designs = [("real", 0, 0)]
    if inject:
        designs.extend(
            (kind, amp, sign)
            for amp in [2, 5, 10, 20]
            for sign in (-1, 1)
            for kind in ["accelerating", "steady"]
        )
    y = np.stack(
        [
            z["disp"] + sign * amp * twins[int(kind == "steady")]
            for kind, amp, sign in designs
        ]
    )
    response = np.abs(a @ y @ w.T) / penalty
    slope = (t - t.mean()) @ y * 365.25 / np.sum((t - t.mean()) ** 2)
    np.testing.assert_allclose(slope[0], z["rate"], atol=1e-5)
    if inject:
        np.testing.assert_allclose(slope[1::2], slope[2::2], atol=1e-9)
    l, m, r = [
        np.stack([np.median(slope[:, ii], axis=1) for ii in block], axis=1)
        for block in bins
    ]
    contrast = (abs(r - l) / 2 + abs(m - (l + r) / 2)) / 2
    np.testing.assert_allclose(contrast[0], z["spatial"][idt], atol=1e-4)
    m2 = contrast / z["gamma"] - base / b["gamma"]
    fields = dict(
        hinge=response[:, 0],
        quadratic=response[:, 1],
        speed=abs(m),
        M0=contrast - base,
        M2=m2,
        M4=m2 / penalty,
    )
    full = max(
        abs(np.median(slope[0, (x >= c - 12.5) & (x < c + 12.5)])) for c in z["centers"]
    )
    rows = []
    for k, (kind, amp, sign) in enumerate(designs):
        row = dict(
            speed_full=full if not amp else np.nan,
            site=site,
            kind=kind,
            amplitude=amp,
            sign=sign,
            lag_days=int(30 - t.max()),
            dx=z["dx"].item(),
            dy=z["dy"].item(),
            n_centers=len(centers),
            pair_error_mmyr=error,
            target=target if amp else np.nan,
        )
        for key, values in fields.items():
            v = values[k]
            row[key] = v.max()
            row[key + "_peak"] = centers[np.argmax(v)]
            if amp:
                tied = centers[np.isclose(v, v.max(), atol=1e-9, rtol=1e-10)]
                row[key + "_hit"] = np.mean(abs(tied - target) <= 12.5)
        rows.append(row)
    return rows


def run(out, delay=0):
    ref = population()
    rows = []
    for s, rec in ref.iterrows():
        with (
            np.load(out / "inputs" / f"{s}_30.npz") as z,
            np.load(out / "inputs" / f"{s}_365.npz") as b,
        ):
            r = scan(z, b, s, rec.case == 0, delay)
            for key, col in zip(
                ["M0", "M2", "M4", "speed_full"],
                ["M0_raw", "M2_norm_diff_comb", "M4_norm_diff_comb_ev", "v30_full"],
            ):
                np.testing.assert_allclose(r[0][key], rec[col], atol=1e-4)
            rows.extend(r)
    df = pd.DataFrame(rows).join(
        ref[["case", "matched_group_id", "incident_type", "incident_date"]],
        on="site",
        validate="many_to_one",
    )
    if delay == 0:
        df.to_csv(out / "measurements.csv", index=False)
    return df


def win(a, b):
    ties = np.isclose(a, b, rtol=1e-10, atol=1e-9)
    return np.where(ties, 0.5, np.greater(a, b).astype(float))


def summarize(values, clusters):
    groups, ix = np.unique(clusters, return_inverse=True)
    sums = np.bincount(ix, weights=values)
    sizes = np.bincount(ix)
    samples = np.random.default_rng(SEED).integers(
        len(groups), size=(10000, len(groups))
    )
    means = sums[samples].sum(axis=1) / sizes[samples].sum(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return dict(
        mean=np.mean(values), lo=lo, hi=hi, units=len(values), clusters=len(groups)
    )


def injection(df, out):
    stats = []
    for amp, rows in df[df.amplitude > 0].groupby("amplitude"):
        keys = ["site", "matched_group_id", "sign"]
        a = rows.query("kind=='accelerating'").set_index(keys).sort_index()
        b = rows.query("kind=='steady'").set_index(keys).sort_index()
        assert a.index.equals(b.index) and len(a) == 196
        g = a.index.get_level_values("matched_group_id").to_numpy()
        results = {}
        for key in SCORES:
            threshold = np.array(
                [np.quantile(b[key].to_numpy()[g != group], 0.95) for group in g]
            )
            hit = a[key + "_hit"].to_numpy()
            metrics = {
                "twin_win": win(a[key], b[key]),
                "top25": hit,
                "detect": a[key].to_numpy() > threshold,
                "joint": hit * (a[key].to_numpy() > threshold),
                "steady_flag": b[key].to_numpy() > threshold,
            }
            if key in ["speed", "M0", "M2", "M4"]:
                np.testing.assert_allclose(a[key], b[key], atol=1e-9, rtol=0)
            for metric, v in metrics.items():
                results[key, metric] = (
                    pd.Series(v, index=a.index).groupby(level=[0, 1]).mean()
                )
        for metric in metrics:
            results["hinge-quadratic", metric] = (
                results["hinge", metric] - results["quadratic", metric]
            )
        for (key, m), v in results.items():
            stats.append(
                dict(
                    amplitude=amp,
                    method=key,
                    metric=m,
                    **summarize(v.to_numpy(), v.index.get_level_values(1)),
                )
            )
    pd.DataFrame(stats).to_csv(out / "injection.csv", index=False)


def real(df, out):
    obs = df[df.kind == "real"]
    rows = []
    for gid, g in obs.groupby("matched_group_id"):
        case = g[g.case == 1]
        assert len(case) == 1
        case = case.iloc[0]
        ctrl = g[g.case == 0]
        row = dict(
            group=gid,
            site=case.site,
            event=case.incident_type,
            date=case.incident_date,
            gap=case.lag_days,
            controls=len(ctrl),
        )
        for k in SCORES + ["speed_full"]:
            row[k] = win(case[k], ctrl[k]).mean()
        rows.append(row)
    matched = pd.DataFrame(rows)
    matched.to_csv(out / "matched.csv", index=False)
    stats = []
    for label, g in [
        ("all", matched),
        ("other_dates", matched[matched.date != "2018-09-16"]),
        ("failures", matched[matched.event == "failure"]),
        ("nonfailure", matched[matched.event != "failure"]),
    ]:
        z = obs[obs.matched_group_id.isin(g.group)]
        for k in SCORES + ["speed_full"]:
            auc = win(
                z.loc[z.case == 1, k].to_numpy()[:, None],
                z.loc[z.case == 0, k].to_numpy(),
            ).mean()
            for baseline in [None, "M4", "quadratic"]:
                values = g[k] if baseline is None else g[k] - g[baseline]
                stats.append(
                    dict(
                        panel=label,
                        method=k,
                        minus=baseline or "none",
                        pooled_auc=auc if baseline is None else np.nan,
                        **summarize(values.to_numpy(), g.date),
                    )
                )
    pd.DataFrame(stats).to_csv(out / "real.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    path = args.work / "crest_transients"
    parser_cache = args.work / "dam_stage7_results/cohort_checkpoints"
    if parser_cache.exists():
        extract(args.work, path)
    elif not (path / "inputs").is_dir():
        parser.error("Need Stage 7 checkpoints or the extracted pilot inputs")
    df = run(path)
    injection(df, path)
    real(df, path)
    # Exploratory timing check. The same pulse now ends at the index date.
    for lead, folder in [(30, "event_end"), (14, "delay14"), (7, "delay7")]:
        shifted = run(path, lead)
        shifted_out = path / folder
        shifted_out.mkdir(exist_ok=True)
        shifted.to_csv(shifted_out / "measurements.csv", index=False)
        injection(shifted, shifted_out)
    print(path)
