# CrestGuard

Code, regression tests, and archived summary tables for evaluating Sentinel-1 SBAS InSAR screening on embankment dams and tailings facilities: length-matched validation, network-variance normalization (`M2`/`M4`), pre-event-only short-lead and nonlinear-transient tests, and verified-polygon forensic checks.

![Missing-epoch SBAS variance bias and operational false-alarm rates](paper/figures/fig8_stage11_variance_far.png)
*Synthetic epoch-drop variance inflation across 44 US control dams (left) and rolling operational false-alarm rates versus confirmed failures detected at in-sample thresholds (right).*

> All primary screening evaluations use strictly pre-event-only acquisition networks (`0` future-date leaks). Raw Sentinel-1 SLC stacks, Earthdata credentials, and unpublished manuscripts are not included in this repository.

## Key Findings

![Multi-stage study design and matched US benchmark](paper/figures/fig1_multi_stage_design.png)
*Sample progression from single-site Central Asian transfer tests to the blinded, 1:3 length-matched 148-dam continental US benchmark.*

| Check | Cohort | Main metric | Verdict |
|---|---|---|---|
| Length matching (`C30 - V30`) | US pilot vs. benchmark (`n = 132`) | ΔAUC `+0.120` → `+0.005` | Pilot gap did not replicate |
| Missing-epoch SBAS bias (`15 → 10` epochs) | US controls (`n = 44`) | `M0` `+83.3%` → `M2` `+6.9%` | Pair-graph normalization removes most inflation |
| Operational detection (`FAR ≈ 20 ep/100 dy`) | US geotech (`34` cases / `7` failures) | `M0`: `0/34` (`0/7`); `M2`/`M4`: `2/34` (`1/7`) | Low sensitivity at tolerable alarm rates |
| Short-lead SBAS (`lead = 7 d`, `+54` VV scenes) | `7` failures + `21` matched controls | `hinge` `0.640` vs. `M4` `0.762` (Δ `-0.122`) | No gain over linear `M4`; non-Florence drops |
| Internal holdout fusion | `82` US dams (same 148-dam cohort) | `0.758` → `0.553` (vs. InSAR `0.654`) | Multiphysics fusion overfit |
| Tailings transfer | `33` TSFs (`131` windows) | 2D InSAR AUC `0.518–0.544` | Near chance (coherence confounder `0.741`) |
| Large failures (`z = 17–19` polygons) | Toddbrook, Edenville, Swar Chaung, Spencer | SBAS / PS-InSAR / 12-day CCD | No confirmed precursors |

![Temporally restricted 49-dam multiphysics ablation](paper/figures/fig9_stage12_multiphysics_ablation.png)
*Channel ablation by failure mechanism at `lead = 1 d` (left) and lead-time decay of time-varying channels versus the static pre-event InSAR cutoff benchmark (right).*

<details>
<summary>Example verified-polygon forensic diagnostic (Edenville Dam, 2020)</summary>

![Edenville Dam 2020 forensic diagnostic](paper/figures/fig_edenville_2020_journal.png)
*SE east-embankment breach zone (`z = 18`): localized SBAS ASC LOS trough (`-6.33` vs. `-0.69 mm/yr`) is contradicted by opposite-sign full-resolution PS-InSAR (`+4.68 mm/yr`, `n = 14`) and flat 12-day CCD (`z = +1.10`).*

</details>

## Quickstart

Tested on Python 3.12.

### 1. Offline checks (archived tables, no raw SAR required)

```bash
git clone https://github.com/knspvd98/crestguard.git
cd crestguard
python3 -m pip install -r requirements-replay.txt

python3 scripts/evaluate_lead7_pilot.py --replay-archived
python3 -m pytest -q tests/test_crest_transients.py tests/test_lead7_pilot.py
```

### 2. 49-dam multiphysics replay

Use a fresh work directory containing the stage outputs directly:

```bash
export CRESTGUARD_WORK_ROOT="$PWD/outputs"
python3 scripts/replay_pilot.py
```

### 3. Full Sentinel-1 SBAS / PS-InSAR / CCD processing

Full reprocessing requires `python3 -m pip install -e '.[dev,sbas]'`, raw Sentinel-1 SLC stacks, and NASA Earthdata / ASF credentials. Scripts are provided as a record of the conducted analyses rather than a turnkey operational service.

## Repository Layout

| Path | Contents |
|---|---|
| `scripts/` | SBAS processing, `M2`/`M4` variance normalization, GLS transient filtering, multiphysics evaluation, and verification scripts |
| `src/` | Shared package modules |
| `results/stage0_4_sardoba/`, `results/stage5_transfer/` | Central Asian transfer benchmarks |
| `results/stage6_us_pilot/`, `results/stage7_us_external/` | US pilot (`n = 33`) and length-matched benchmark (`n = 148`) |
| `results/followup/stage9/`, `results/followup/stage10/` | 82-dam internal holdout and 33 tailings dams |
| `results/stage11_sbas_variance/` | Missing-epoch bias audit, `M2`/`M4` tables, and quality stratification |
| `results/stage12_multiphysics_pilot/` | 49-dam pre-event-only multiphysics ablation and mask audit |
| `results/stage13_ps_ccd_water_dams/`, `results/large_dams_verified/` | PS-InSAR, CCD, and verified polygons |
| `results/stage14_transients_lead7/` | Nonlinear transient filter and `lead = 7 d` SBAS pilot (`n = 28`) |
| `results/kz/` | Six-site Kazakhstan inspection replay ([`results/kz/README.md`](results/kz/README.md)) |
| `paper/figures/` | Tracked summary figures |
| `tests/` | Unit and regression tests |

## Citation & License

MIT License. Citation metadata is provided in `CITATION.cff`. Research code is provided as-is for reproducibility and auditability.
