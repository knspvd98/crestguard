![CrestGuard — Sentinel-1 SBAS InSAR screening and forensic validation for embankment dams and tailings](assets/crestguard-banner.jpg)

CrestGuard uses Sentinel-1 radar to study how dams moved before they failed. The first case was Sardoba Dam in Uzbekistan, where the embankment gave way on 1 May 2020.

![Sardoba before and after the breach. The star marks G2. The blue line shows the decline in seasonal deformation contrast from 2015/16 to 2019/20.](assets/sardoba.png)

**The star marks G2**, a point in the breach zone. The Sentinel-2 maps show the waterline before and after the failure. The [radar analysis](results/stage0_4_sardoba/g2.csv) compares movement along two adjacent 150 m sections near the water’s edge and repeats the comparison farther inland.

At G2, the contrast between those two measurements fell from **18.08 to 5.06 mm/year** over five consecutive June–March seasons. In the last full season before the breach, [G2 ranked 160th](results/stage0_4_sardoba/report.md) by absolute contrast.

The 90-day estimate rose from 1.28 to 8.08 mm/year when the window ended on 17 April instead of 24 March. With only eight observations in each window, the data could not establish sustained acceleration.

At Sardoba, a logarithmic model reduced the forecast error for deformation contrast by 23% compared with simply carrying the last measurement forward. The simpler forecast had lower average error at [all five other sites](results/stage0_4_sardoba/rmse.csv).

[Full figure](paper/figures/fig2_sardoba_transfer.png). Maps contain modified Copernicus Sentinel-2 data (2020).

## Edenville, Michigan

[![Edenville Dam before and after the breach. The red outline marks the same section of the east embankment in both views.](assets/edenville.png)](paper/figures/fig_edenville_2020_journal.png)

The east embankment of Edenville Dam failed on 19 May 2020. The image on the right shows the breach. The red outline on the left marks the same area before the failure.

Even with the breach location known, [two radar analyses](results/large_dams_verified/verified_summary.json) disagreed on which way the embankment had moved. At that spot, SBAS estimated a median velocity of −6.33 mm/year along the satellite’s line of sight. Persistent scatterer InSAR gave +4.68 mm/year.

## Choosing which dams to inspect

The [US study](results/stage7_us_external/report.md) covered 148 dams. The main comparison matched 34 dams with reported geotechnical incidents to 98 controls with similar crest lengths.

The [13 highest-ranked dams](results/stage7_us_external/inspection_budget.csv) out of 132 included **5 of the 34 incident sites**. Choosing 13 dams at random would have found 3.35 on average.

Removing five of 15 observation dates at 44 control dams raised the raw score by a median of 83%. [Adjusting for the available image pairs](results/stage11_sbas_variance/epoch_drop_stress_test_summary.csv) cut that increase to 7%.

The [adjusted score](results/stage11_sbas_variance/method_comparison_auc_far.csv) flagged **one of seven confirmed failures**. The threshold was set on the same data to allow about 20 false alarms per 100 dam-years.

## Choosing where to inspect

At [Voroshilovskoye, Kazakhstan](results/kz/README.md), the analysis ranked 25 m sections of the embankment by speed of movement. With a cutoff 30 days before the breach, the top section on each track included the estimated breach location. With a 180-day cutoff, both missed it.

The two tracks observed a single failure. The other five sites in Kazakhstan have no verified outcomes, so their alerts cannot be classified as false alarms.

<details>
<summary>Study data and methods</summary>

- [Central Asian sites and alternative inspection methods](results/stage5_transfer/)
- [US pilot](results/stage6_us_pilot/) and [82-dam holdout](results/followup/stage9/)
- [Tailings facilities](results/followup/stage10/) and [four case studies](results/large_dams_verified/)
- [False alarms and missed failures](results/stage11_sbas_variance/method_comparison_auc_far.csv)
- [Radar, optical imagery and hydrology](results/stage12_multiphysics_pilot/)
- [Seven-day and 30-day comparisons](results/stage14_transients_lead7/README.md)

</details>

## Reproduce the results

This example uses Python 3.12 and the archived scores for seven failures and 21 controls. No satellite downloads are needed.

```bash
git clone https://github.com/knspvd98/crestguard.git
cd crestguard
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-replay.txt pytest
python scripts/evaluate_lead7_pilot.py --replay-archived
```

The script recalculates the seven-day and 30-day results and checks them against [four archived tables](results/stage14_transients_lead7/).

<details>
<summary>Run the regression tests and the 49-dam study</summary>

```bash
python -m pytest -q tests/test_crest_transients.py tests/test_lead7_pilot.py
CRESTGUARD_WORK_ROOT="$PWD/outputs" python scripts/replay_pilot.py
```

The second command rebuilds the features and scores in `outputs/stage12_multiphysics_pilot/` and checks them against [four reference tables](results/stage12_multiphysics_pilot/). Use a fresh output directory.

</details>

<details>
<summary>Work with raw Sentinel-1 scenes</summary>

The [processing scripts](scripts/) use Sentinel-1 Single Look Complex (SLC) data. Install the extra dependencies with `python -m pip install -e '.[dev,sbas]'`. Download the raw scenes from the Alaska Satellite Facility using a NASA Earthdata account. Some analyses also require intermediate files that are unavailable in this repository.

</details>

[Citation and license (MIT)](CITATION.cff)
