"""Evaluate lead=7d vs lead=30d on the 7 confirmed US geotechnical failures + 21 matched controls.

Reuses the exact frozen detector, spatial template, generalized least squares operator,
and Stage 11 M0/M2/M4/speed formulas from scripts/crest_transients.py.

Supports:
  --replay-archived   Recompute AUC, paired ΔAUC, and group concordance directly from
                      results/stage14_transients_lead7/lead7_scores_{30d,7d}.csv and
                      assert agreement with the archived summary CSVs (atol=1e-4).
  --work-root PATH    Root directory containing crest_transients/inputs/ and
                      lead7_pilot/{downloads,inputs_7}/ for full checkpoint replay
                      (defaults to CRESTGUARD_WORK_ROOT env var or <repo>/outputs).
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import sys
import types
from pathlib import Path
from zipfile import ZipFile

try:
    import xarray  # noqa: F401
except ModuleNotFoundError:
    sys.modules["xarray"] = types.ModuleType("xarray")

import numpy as np
import pandas as pd
from shapely import LineString, distance, line_locate_point, points

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from crest_transients import SCORES, filters, win  # noqa: E402
from dam_stage5 import solve  # noqa: E402
from dam_stage7_sbas import apply_dry_mask  # noqa: E402
from run_stage11_step1_variance import causal_sbas_gamma  # noqa: E402

ARCHIVED_DIR = ROOT / "results" / "stage14_transients_lead7"
SEED = 20261227
N_BOOT = 10000
ALL_SCORES = SCORES + ["speed_full"]


def default_work_root() -> Path:
    env = os.environ.get("CRESTGUARD_WORK_ROOT")
    return Path(env) if env else ROOT / "outputs"


def load_cohort() -> pd.DataFrame:
    ref = pd.read_csv(ROOT / "results/stage11_sbas_variance/cohort_variance_features.csv")
    gids = sorted(
        ref.loc[
            (ref["stratum"] == "geotech") & (ref["incident_type"] == "failure") & ref["usable"],
            "matched_group_id",
        ].unique()
    )
    grp = (
        ref[ref["usable"] & ref["matched_group_id"].isin(gids)]
        .sort_values(["matched_group_id", "case", "site"], ascending=[True, False, True])
        .reset_index(drop=True)
    )
    assert len(grp) == 28 and grp["case"].sum() == 7
    return grp


def extract_lead7_inputs(cohort: pd.DataFrame, out_dir: Path) -> pd.DataFrame:
    plan = json.loads(gzip.decompress((ROOT / "aoi/transfer/stage7/plan.json.gz").read_bytes()).decode())
    dl_dir = out_dir / "downloads"
    cache = out_dir / "inputs_7"
    cache.mkdir(parents=True, exist_ok=True)
    site_set = set(cohort["site"].tolist())
    inc_map = cohort.set_index("site")["incident_date"].to_dict()

    found: dict[str, bytes] = {}
    for zp in sorted(dl_dir.rglob("lead7_part*.zip")):
        with ZipFile(zp) as z:
            for name in z.namelist():
                base = Path(name).name
                if base.endswith("_7.npz"):
                    s = base[:-6]
                    if s in site_set:
                        found[s] = z.read(name)
    for p in sorted(dl_dir.rglob("*_7.npz")):
        s = p.name[:-6]
        if s in site_set and s not in found:
            found[s] = p.read_bytes()

    audit_rows = []
    for site in sorted(site_set):
        assert site in found, f"Missing lead=7 checkpoint for {site}"
        with np.load(io.BytesIO(found[site]), allow_pickle=False) as z:
            row = json.loads(str(z["result"]))
            assert row["site"] == site and row["tag"] == "7"
            assert row["status"] == "ok", f"{site} status={row['status']}"
            d = z["dates"].astype("datetime64[D]")
            inc = np.datetime64(inc_map[site])
            stop = np.datetime64(row["cutoff"])
            assert stop == inc - np.timedelta64(7, "D"), f"{site}: stop={stop} != inc-7"
            assert d.max() <= stop, f"FUTURE LEAK {site}: {d.max()} > {stop}"
            assert d.min() >= stop - np.timedelta64(179, "D"), f"START LEAK {site}: {d.min()}"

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
            pf = pd.DataFrame.from_records(z["profile"])
            coord = line_locate_point(axis, pts[ok])
            delta = coord[None, :] - pf.center.to_numpy()[:, None]
            mid = (delta >= -12.5) & (delta < 12.5)
            np.testing.assert_allclose(
                np.nanmedian(np.where(mid, sol["rate"][ok], np.nan), axis=1),
                pf.middle,
                atol=1e-4,
            )
            vals = dict(
                centers=pf.center.to_numpy(),
                spatial=((pf.differential + pf.curvature) / 2).to_numpy(),
                gamma=causal_sbas_gamma(d, z["edges"])["gamma_comb"],
                x=coord,
                disp=sol["disp"][:, ok],
                rate=sol["rate"][ok],
                edges=z["edges"],
                t=(d - stop).astype(int),
                pairs=tr["pair_los"][:, idx],
                dx=np.diff(np.unique(tr["pair_xy"][:, 0])).min(),
                dy=np.diff(np.unique(tr["pair_xy"][:, 1])).min(),
            )
            np.savez_compressed(cache / f"{site}_7.npz", **vals)
            audit_rows.append(
                dict(
                    site=site,
                    incident_date=str(inc),
                    cutoff_7=str(stop),
                    first_7=str(d.min()),
                    last_7=str(d.max()),
                    epochs_7=int(len(d)),
                    pairs_7=int(len(z["edges"])),
                    gap_7_days=int((inc - d.max()).astype(int)),
                    status=row["status"],
                    runtime_s=row.get("runtime_s", np.nan),
                    future_leak=0,
                    n_centers_7=int(len(pf)),
                )
            )
    adf = pd.DataFrame(audit_rows)
    adf.to_csv(out_dir / "checkpoint_audit_7.csv", index=False)
    print(f"Extracted and verified {len(adf)}/28 lead=7d checkpoints (0 future leaks).", flush=True)
    return adf


def score_site(z_path: Path, b_path: Path, site: str, lead: int) -> dict:
    with np.load(z_path) as z, np.load(b_path) as b:
        centers, idt, idb = np.intersect1d(z["centers"], b["centers"], return_indices=True)
        x = z["x"]
        t = z["t"].astype(float)
        a, w = filters(t, z["edges"], x, centers)
        base = b["spatial"][idb]
        penalty = np.sqrt(2 * np.log(len(centers)))
        bins = []
        for offset in [-25, 0, 25]:
            s = x[None, :] - centers[:, None] - offset
            bins.append([np.flatnonzero(m) for m in (s >= -12.5) & (s < 12.5)])
        y = z["disp"]
        response = np.abs(a @ y @ w.T) / penalty
        slope = (t - t.mean()) @ y * 365.25 / np.sum((t - t.mean()) ** 2)
        np.testing.assert_allclose(slope, z["rate"], atol=1e-5)
        l, m, r = [np.array([np.median(slope[ii]) for ii in block]) for block in bins]
        contrast = (np.abs(r - l) / 2 + np.abs(m - (l + r) / 2)) / 2
        np.testing.assert_allclose(contrast, z["spatial"][idt], atol=1e-4)
        m2 = contrast / z["gamma"] - base / b["gamma"]
        fields = dict(
            hinge=response[0],
            quadratic=response[1],
            speed=np.abs(m),
            M0=contrast - base,
            M2=m2,
            M4=m2 / penalty,
        )
        full = max(
            abs(np.median(slope[(x >= c - 12.5) & (x < c + 12.5)])) for c in z["centers"]
        )
        row = dict(
            site=site,
            lead=lead,
            epochs=len(t),
            pairs=len(z["edges"]),
            n_centers_common=len(centers),
            lag_days=int(lead - t.max()),
            speed_full=float(full),
        )
        for k, v in fields.items():
            row[k] = float(v.max())
            row[k + "_peak_m"] = float(centers[int(np.argmax(v))])
        return row


def stratified_boot_auc(cases: np.ndarray, ctrls: np.ndarray, rng: np.random.Generator) -> tuple[float, float, float]:
    pt = float(win(cases[:, None], ctrls[None, :]).mean())
    c_idx = rng.integers(0, len(cases), size=(N_BOOT, len(cases)))
    k_idx = rng.integers(0, len(ctrls), size=(N_BOOT, len(ctrls)))
    boots = np.empty(N_BOOT, dtype=float)
    step = 500
    for i in range(0, N_BOOT, step):
        ci = cases[c_idx[i : i + step]][:, :, None]
        ki = ctrls[k_idx[i : i + step]][:, None, :]
        boots[i : i + step] = win(ci, ki).mean(axis=(1, 2))
    lo, hi = np.quantile(boots, [0.025, 0.975])
    return pt, float(lo), float(hi)


def stratified_boot_delta_auc(
    cases_a: np.ndarray,
    ctrls_a: np.ndarray,
    cases_b: np.ndarray,
    ctrls_b: np.ndarray,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    pt = float(win(cases_a[:, None], ctrls_a[None, :]).mean() - win(cases_b[:, None], ctrls_b[None, :]).mean())
    c_idx = rng.integers(0, len(cases_a), size=(N_BOOT, len(cases_a)))
    k_idx = rng.integers(0, len(ctrls_a), size=(N_BOOT, len(ctrls_a)))
    boots = np.empty(N_BOOT, dtype=float)
    step = 500
    for i in range(0, N_BOOT, step):
        ci = c_idx[i : i + step]
        ki = k_idx[i : i + step]
        auca = win(cases_a[ci][:, :, None], ctrls_a[ki][:, None, :]).mean(axis=(1, 2))
        aucb = win(cases_b[ci][:, :, None], ctrls_b[ki][:, None, :]).mean(axis=(1, 2))
        boots[i : i + step] = auca - aucb
    lo, hi = np.quantile(boots, [0.025, 0.975])
    return pt, float(lo), float(hi)


def eval_panel(sub: pd.DataFrame, lead: int, panel: str, rng: np.random.Generator) -> tuple[list[dict], list[dict]]:
    cases = sub[sub["case"] == 1]
    ctrls = sub[sub["case"] == 0]
    auc_rows = []
    for k in ALL_SCORES:
        pt, lo, hi = stratified_boot_auc(cases[k].to_numpy(), ctrls[k].to_numpy(), rng)
        concs = []
        for _, g in sub.groupby("matched_group_id"):
            cs = g.loc[g["case"] == 1, k].to_numpy()
            ct = g.loc[g["case"] == 0, k].to_numpy()
            assert len(cs) == 1
            concs.append(float(win(cs[:, None], ct[None, :]).mean()))
        auc_rows.append(
            dict(
                lead=lead,
                panel=panel,
                n_cases=len(cases),
                n_controls=len(ctrls),
                method=k,
                auc=round(pt, 4),
                auc_lo=round(lo, 4),
                auc_hi=round(hi, 4),
                within_group_concordance=round(float(np.mean(concs)), 4),
            )
        )
    delta_rows = []
    for k in ["hinge", "quadratic"]:
        pt, lo, hi = stratified_boot_delta_auc(
            cases[k].to_numpy(),
            ctrls[k].to_numpy(),
            cases["M4"].to_numpy(),
            ctrls["M4"].to_numpy(),
            rng,
        )
        delta_rows.append(
            dict(
                lead=lead,
                panel=panel,
                contrast=f"{k} - M4",
                delta_auc=round(pt, 4),
                lo=round(lo, 4),
                hi=round(hi, 4),
            )
        )
    return auc_rows, delta_rows


def summarize_scores(df30: pd.DataFrame, df7: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    all_auc: list[dict] = []
    all_delta: list[dict] = []
    lead_delta_rows: list[dict] = []

    for lead, df in [(30, df30), (7, df7)]:
        for panel, sub in [
            ("all_7_failures", df),
            ("excl_2018_09_16_florence_4", df[df["incident_date"] != "2018-09-16"]),
        ]:
            ar, dr = eval_panel(sub, lead, panel, rng)
            all_auc.extend(ar)
            all_delta.extend(dr)

    for panel, cond in [
        ("all_7_failures", lambda d: d),
        ("excl_2018_09_16_florence_4", lambda d: d[d["incident_date"] != "2018-09-16"]),
    ]:
        s30 = cond(df30).sort_values("site").reset_index(drop=True)
        s7 = cond(df7).sort_values("site").reset_index(drop=True)
        assert (s30["site"] == s7["site"]).all()
        m_case = (s30["case"] == 1).to_numpy()
        m_ctrl = (s30["case"] == 0).to_numpy()
        for k in ALL_SCORES:
            pt, lo, hi = stratified_boot_delta_auc(
                s7[k].to_numpy()[m_case],
                s7[k].to_numpy()[m_ctrl],
                s30[k].to_numpy()[m_case],
                s30[k].to_numpy()[m_ctrl],
                rng,
            )
            lead_delta_rows.append(
                dict(
                    panel=panel,
                    method=k,
                    delta_auc_7_minus_30=round(pt, 4),
                    lo=round(lo, 4),
                    hi=round(hi, 4),
                )
            )

    grp_rows = []
    for gid in sorted(df30["matched_group_id"].unique()):
        g30 = df30[df30["matched_group_id"] == gid]
        g7 = df7[df7["matched_group_id"] == gid]
        c30 = g30[g30["case"] == 1].iloc[0]
        c7 = g7[g7["case"] == 1].iloc[0]
        k30 = g30[g30["case"] == 0]
        k7 = g7[g7["case"] == 0]
        row = dict(
            group=gid,
            site=c30["site"],
            dam_name=c30["dam_name"],
            state=c30["state"],
            incident_date=c30["incident_date"],
            gap_30=int(c30["lag_days"]),
            gap_7=int(c7["lag_days"]),
            epochs_30=int(c30["epochs"]),
            epochs_7=int(c7["epochs"]),
        )
        for k in ALL_SCORES:
            row[f"{k}_conc_30"] = round(float(win(c30[k], k30[k]).mean()), 4)
            row[f"{k}_conc_7"] = round(float(win(c7[k], k7[k]).mean()), 4)
        grp_rows.append(row)

    return (
        pd.DataFrame(all_auc),
        pd.DataFrame(all_delta),
        pd.DataFrame(lead_delta_rows),
        pd.DataFrame(grp_rows),
    )


def replay_archived() -> None:
    df30 = pd.read_csv(ARCHIVED_DIR / "lead7_scores_30d.csv")
    df7 = pd.read_csv(ARCHIVED_DIR / "lead7_scores_7d.csv")
    auc_df, delta_df, lead_delta_df, grp_df = summarize_scores(df30, df7)

    checks = [
        ("lead7_auc_comparison.csv", auc_df, ["auc", "auc_lo", "auc_hi", "within_group_concordance"]),
        ("lead7_delta_vs_m4.csv", delta_df, ["delta_auc", "lo", "hi"]),
        ("lead7_delta_7_minus_30.csv", lead_delta_df, ["delta_auc_7_minus_30", "lo", "hi"]),
        (
            "lead7_group_concordance.csv",
            grp_df,
            [c for c in grp_df.columns if c.endswith("_conc_30") or c.endswith("_conc_7")],
        ),
    ]
    for fname, computed, num_cols in checks:
        archived = pd.read_csv(ARCHIVED_DIR / fname)
        assert len(computed) == len(archived), f"{fname}: row count {len(computed)} != {len(archived)}"
        for col in num_cols:
            np.testing.assert_allclose(
                computed[col].to_numpy(dtype=float),
                archived[col].to_numpy(dtype=float),
                atol=1e-4,
                err_msg=f"Mismatch in {fname} column {col}",
            )
    print(
        f"evaluate_lead7_pilot --replay-archived: OK "
        f"(28 dams, SEED={SEED}, N_BOOT={N_BOOT}, atol=1e-4 against 4 archived CSVs)."
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--replay-archived", action="store_true", help="Replay statistics from archived score CSVs.")
    ap.add_argument("--work-root", type=Path, default=None, help="Work root containing crest_transients/ and lead7_pilot/.")
    args = ap.parse_args()

    if args.replay_archived:
        replay_archived()
        return

    work_root = args.work_root if args.work_root is not None else default_work_root()
    out_dir = work_root / "lead7_pilot"
    ct_inputs = work_root / "crest_transients" / "inputs"

    cohort = load_cohort()
    dl_dir = out_dir / "downloads"
    has_7 = dl_dir.exists() and (any(dl_dir.rglob("lead7_part*.zip")) or any(dl_dir.rglob("*_7.npz")))
    if has_7:
        extract_lead7_inputs(cohort, out_dir)

    rows_30 = []
    rows_7 = []
    for _, rec in cohort.iterrows():
        s = rec["site"]
        r30 = score_site(ct_inputs / f"{s}_30.npz", ct_inputs / f"{s}_365.npz", s, 30)
        for key, col in zip(["M0", "M2", "M4", "speed_full"], ["M0_raw", "M2_norm_diff_comb", "M4_norm_diff_comb_ev", "v30_full"]):
            np.testing.assert_allclose(r30[key], rec[col], atol=1e-4)
        rows_30.append(r30)
        if has_7:
            r7 = score_site(out_dir / "inputs_7" / f"{s}_7.npz", ct_inputs / f"{s}_365.npz", s, 7)
            rows_7.append(r7)

    meta_cols = ["site", "matched_group_id", "case", "incident_date", "incident_type", "dam_name", "state"]
    df30 = pd.DataFrame(rows_30).merge(cohort[meta_cols], on="site", validate="one_to_one")
    df30.to_csv(out_dir / "scores_lead30.csv", index=False)
    print("Verified lead=30d replay on all 28 dams (exact match to Stage 11 atol=1e-4).", flush=True)

    if not has_7:
        print("No lead=7d downloads found yet; skipping lead=7d evaluation.", flush=True)
        return

    df7 = pd.DataFrame(rows_7).merge(cohort[meta_cols], on="site", validate="one_to_one")
    df7.to_csv(out_dir / "scores_lead7.csv", index=False)

    auc_df, delta_df, lead_delta_df, grp_df = summarize_scores(df30, df7)
    auc_df.to_csv(out_dir / "auc_comparison.csv", index=False)
    delta_df.to_csv(out_dir / "delta_auc_detector_vs_M4.csv", index=False)
    lead_delta_df.to_csv(out_dir / "delta_auc_lead7_vs_lead30.csv", index=False)
    grp_df.to_csv(out_dir / "group_concordance.csv", index=False)

    print("\n=== AUC COMPARISON ===")
    print(auc_df.to_string(index=False))
    print("\n=== PAIRED ΔAUC (DETECTOR - M4) ===")
    print(delta_df.to_string(index=False))
    print("\n=== PAIRED ΔAUC (LEAD=7d - LEAD=30d) ===")
    print(lead_delta_df.to_string(index=False))
    print("\n=== WITHIN-GROUP CONCORDANCE ===")
    print(grp_df.to_string(index=False))


if __name__ == "__main__":
    main()
