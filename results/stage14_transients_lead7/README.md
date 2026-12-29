# Stage 14: Nonlinear Crest Transients and Short-Lead (7-Day) SBAS Pilot

Lightweight summary tables archived from the pre-event-only nonlinear GLS transient-filter evaluation (`scripts/crest_transients.py`, 132 matched US geotechnical dams) and the short-lead (`lead = 7 d`) SBAS pilot (`scripts/evaluate_lead7_pilot.py`, 7 confirmed US geotechnical failures + 21 matched controls, +54 Sentinel-1 VV scenes, 0 future-date leaks).

No intermediate `.npz` arrays, imagery, or Kaggle job archives are stored here.

## Archived Files

### Nonlinear GLS transient test (`crest_transients.py`, `lead = 30 d`, 132 dams)
- `transients_injection.csv` — Velocity-matched synthetic injection results on 98 geotechnical controls across peak amplitudes `2, 5, 10, 20 mm` (`hinge`, `quadratic`, `M4`, `M2`, `M0`, `speed`), reporting `twin_win`, `top25`, `detect`, `joint`, and `steady_flag` with cluster-bootstrap 95% CIs (`units=98`, `clusters=34`).
- `transients_real_34groups.csv` — Real-event discrimination across `all` (34 groups, 30 date clusters), `other_dates` (30 groups, 29 clusters), and `failures` (7 confirmed failures, 5 date clusters), including `pooled_auc`, within-group concordance `mean`, and paired contrasts vs. `M4` and `quadratic`.
- `transients_matched_groups.csv` — Per-group within-matched-group concordance scores (`30 d` cutoff) for all 34 geotechnical matched groups.
- `asf_schedule_7failures.csv` — Sentinel-1 ASF acquisition cadence summary for the 7 confirmed failures across nominal leads (`30, 14, 7, 1 d`) and hypothetical ramp onsets (`7, 14, 30, 45, 60 d`), reporting `last_gap`, `post_onset`, and `fraction_at_last`.

### Short-lead (`lead = 7 d`) SBAS pilot (`evaluate_lead7_pilot.py`, 28 dams)
- `lead7_auc_comparison.csv` — ROC-AUC, 95% stratified bootstrap CIs (`SEED=20261227`, `10,000` resamples), and within-group concordance for `lead=30 d` and `lead=7 d` across `all_7_failures` (7 vs. 21) and `excl_2018_09_16_florence_4` (4 vs. 12).
- `lead7_delta_vs_m4.csv` — Paired bootstrap ΔAUC (`hinge - M4`, `quadratic - M4`) at both leads and panels.
- `lead7_delta_7_minus_30.csv` — Paired bootstrap ΔAUC (`lead=7 d - lead=30 d`) for each detector and baseline.
- `lead7_group_concordance.csv` — Per-group concordance and gap/epoch counts for the 7 matched failure groups.
- `lead7_scores_30d.csv` / `lead7_scores_7d.csv` — Site-level detector and baseline scores for all 28 dams at `30 d` and `7 d` cutoffs (used by `--replay-archived`).
- `lead7_scene_audit.csv` — ASF catalog audit for all 28 dams (`sum(n_new_in_gap) == 54`, `future_leak == 0` on every row).
- `lead7_checkpoint_audit.csv` — Completed `lead = 7 d` SBAS checkpoint audit (`28/28 ok`, `future_leak == 0`).
- `lead7_manifest.json` — Frozen pre-event-only scene manifest for the 28-dam pilot.
- `lead7_support_intersection.csv` — Common-center support and `changed` indicator across the 28 dams comparing `30 d` and `7 d` networks.
- `lead7_fixed_vs_native_pairs.csv` — Pairwise concordance sensitivity comparing fixed intersected centers vs. native window centers at `7 d` and `30 d`.

## Offline Reproduction

```bash
python3 scripts/evaluate_lead7_pilot.py --replay-archived
PYTHONPATH=scripts python3 -m pytest -q tests/test_crest_transients.py tests/test_lead7_pilot.py
```

Full SBAS re-extraction from checkpoints requires setting `CRESTGUARD_WORK_ROOT` (or passing `--work-root`) to a directory containing `crest_transients/inputs/` and `lead7_pilot/downloads/`.
