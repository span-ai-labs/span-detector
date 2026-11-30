# Span detector on real serial ctDNA: TRACERx (first real-patient test)

Date: 2026-09-27. Script: `scripts/tracerx_realdata.py`. Raw numbers: `results/tracerx_realdata.json`.

**Data.** Public per-draw table from Black et al., *Cell* 2025 (TRACERx), Zenodo
DOI 10.5281/zenodo.14829518, CC-BY 4.0, `MRDv6.tsv` (sha256 `8cbe9945…8c8e`).
This is early-stage resected NSCLC under post-operative surveillance. It is not the
setting the detector was simulated in (metastatic HR+/HER2- breast cancer on therapy).

**Cohort.** Post-operative draws only. Synchronous primaries and R1/R2 margins
were excluded. Relapsers keep only draws taken before relapse. That leaves
350 patients, 131 of whom relapsed, with 2,183 draws.

**Plan.** The plan was fixed in the script header before any detector was run.
Each detector's threshold was set so that 10% of non-relapsers in a calibration
half would ever alarm. It was then tested on the other half, over 200 random splits.
The primary metric is the share of *all* relapsers flagged at least 84 days
(12 weeks) before relapse.

## Primary result: a clear loss

| Detector | Early sens. (≥84 d) | Any-lead sens. | Median lead | Test FAR |
|---|---|---|---|---|
| Snapshot (per-draw call) | **54%** [34–65] | 70% | 201 d | 9% |
| Slope-CUSUM | 41% [33–49] | 53% | 173 d | 9% |
| CP-BLG (published, unchanged) | 21% [10–30] | 32% | 200 d | 5% |
| CP-BLG-faint (p<0.1 counts as detection) | 23% [16–32] | 34% | 222 d | 7% |

CP-BLG minus snapshot, early sensitivity: **−34 points** [−49, −9]. CP-BLG was
worse in 100% of the 200 splits.

For reference, the paper's own "any detection" rule on the full cohort gives
76% sensitivity, 62% early sensitivity and a 12% false-alarm rate.

## Why (post-hoc diagnostics)

- **Too few draws.** 65 of the 131 relapsers have fewer than 3 post-op draws
  before relapse. CP-BLG cannot score before its third draw. Draws are about
  17 weeks apart; the simulation assumed much denser sampling.
- **The signal is present from the start.** 72 of the 81 relapses caught
  ≥84 days early were already positive at the first or second post-op draw.
  In MRD, residual disease tends to be detectable from the landmark draw. The
  detector looks for an upward change away from a flat background, and that
  change mostly isn't there to find.
- **Faint sub-threshold draws did not rescue it.** Counting p<0.1 draws as
  detections moved early sensitivity from 21% to 23%.

## Exploratory (not pre-specified, underpowered)

In patients negative at their first two post-op draws (208 patients, 29 relapsers),
CP-BLG minus snapshot was −9 points [−24, +6]. The false-alarm rates were not
matched across detectors, and each test half held only about 14 relapsers.
This subgroup is uninformative in either direction.

## What this does and does not say

It says the published detector, applied as is, adds nothing to per-draw calls for
post-surgical MRD surveillance with sparse draws, and does worse than them. It does
not test the setting the method was designed for: resistance *emerging* under
therapy in metastatic disease, with regular on-treatment draws. That remains
untested on real patients.

## Addendum: faint draws before the first detection (post-hoc, descriptive)

This covers post-op draws called "not detected" in patients with no earlier post-op
detection. It asks how often the next draw was called detected:

| Draw type | Draws | Next draw detected |
|---|---|---|
| Faint (p 0.001–0.1) | 50 | 17 (34.0%) |
| Clean (p ≥ 0.1) | 1,599 | 28 (1.8%) |

In the 17 patients concerned, the faint draw came a median of 121 days before the
first called detection. 14 of the 17 relapsed. This is draw-level signal. The
published detector did not turn it into earlier relapse flags (see above).
