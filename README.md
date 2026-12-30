# CrestGuard

Code and summary tables for evaluating Sentinel-1 SBAS InSAR screening of embankment dams and tailings facilities: matched validation, SBAS network-variance normalization, pre-event-only short-lead and transient tests, and forensic checks.

## Layout

- `scripts/` -- SBAS processing, variance normalization, transient filtering, multiphysics evaluation, and verification scripts
- `src/` -- Shared package modules
- `results/` -- Archived summary CSV/JSON outputs (no raw imagery or `.npz` stacks)
  - `stage0_4_sardoba/`, `stage5_transfer/` -- Central Asia transfer benchmarks
  - `stage6_us_pilot/`, `stage7_us_external/` -- US pilot (n=33) and length-matched benchmark (n=148)
  - `followup/stage9/`, `followup/stage10/` -- 82-dam internal holdout and 33 tailings dams
  - `stage11_sbas_variance/` -- Missing-epoch variance bias and `M2`/`M4` normalization
  - `stage12_multiphysics_pilot/` -- 49-dam pre-event-only multiphysics ablation
  - `stage13_ps_ccd_water_dams/`, `large_dams_verified/` -- PS-InSAR, CCD, and verified polygons
  - `stage14_transients_lead7/` -- Nonlinear transient filter and `lead=7 d` SBAS pilot (n=28)
  - `kz/` -- Six-site Kazakhstan inspection replay (see [`results/kz/README.md`](results/kz/README.md))
- `tests/` -- Unit and regression tests

## Quickstart

Tested on Python 3.12.

```bash
git clone https://github.com/knspvd98/crestguard.git
cd crestguard
python3 -m pip install -r requirements-replay.txt

# Offline checks against archived summary tables
python3 scripts/evaluate_lead7_pilot.py --replay-archived
python3 -m pytest -q tests/test_crest_transients.py tests/test_lead7_pilot.py
```

For the 49-dam multiphysics replay, set a fresh work directory:

```bash
export CRESTGUARD_WORK_ROOT="$PWD/outputs"
python3 scripts/replay_pilot.py
```

Full SBAS / PS-InSAR / CCD processing requires the full optional dependencies (`pip install -e '.[dev,sbas]'`) and raw Sentinel-1 stacks.

## Key Results

| Check | Cohort | Main metric |
|---|---|---|
| Length matching (`C30 - V30`) | US pilot vs. benchmark (n=132) | ΔAUC `+0.120` → `+0.005` |
| Missing-epoch SBAS bias (`15 → 10` epochs) | US controls (n=44) | `M0` `+83.3%` → `M2` `+6.9%` |
| Operational detection (`FAR ≈ 20/100 dy`) | US geotech (34 cases / 7 failures) | `M0`: `0/34` (`0/7`); `M2`/`M4`: `2/34` (`1/7`) |
| Short-lead SBAS (`lead=7 d`, `+54` scenes) | 7 failures + 21 matched controls | `hinge` `0.640` vs. `M4` `0.762` (Δ `-0.122`) |
| Internal holdout fusion | 82 US dams | `0.758` → `0.553` (vs. InSAR `0.654`) |
| Tailings transfer | 33 TSFs | 2D InSAR AUC `0.518–0.544` |
| Large failures (`z=17–19` polygons) | Toddbrook, Edenville, Swar Chaung, Spencer | No confirmed precursors |

## License

MIT. Citation metadata is in `CITATION.cff`.
