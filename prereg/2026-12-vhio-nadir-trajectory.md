# Pre-registration: nadir-relative trajectory vs latest ctDNA value, VHIO immunotherapy cohort

Written and committed 2026-12-06, before any detector in this file is run against
outcomes. The commit that adds this file is the timestamp. Analysis code written
afterwards must implement exactly this; any deviation is listed in the write-up as a
deviation.

Why this test: on TRACERx (post-surgery surveillance) CP-Q tied the per-draw call, and on
the metastatic HR+ breast set (Mouhanna 2025) both Span detectors lost to the study's own
nadir-relative rule (`results/real-data-2026-12.md`). The lesson was that on therapy the
right null is each patient's own nadir, not a flat background shared by all patients. This
tests that design change on a larger metastatic, on-therapy cohort. The cohort is
pan-tumour on immunotherapy, not targeted therapy, so any result is described as such
and a win is a first real-patient win to be replicated in a targeted-therapy cohort.

The authors' analysis notebook in the same Zenodo record (`AllFiguresForUploadVHIO.ipynb`)
and the paper's results have not been read and will not be read before the run.

## 0. What the analyst has already seen (not a blind analysis)

On 5 Dec 2026, while checking the file's structure:
- The sheet and column names.
- The first three SampleData rows, which include those three patients' PFS values.
- These counts:
  - 202 patients, 224 patient-lines, 1,455 draws.
  - Lines per patient: 1,313 draws in line 1, 130 in line 2, 12 in line 3.
  - Draws per line: median 5, IQR 3 to 7, maximum 34.
  - Draw days from -27 to 1,849.
  - 1,307 of 1,455 draws detected; LoD from 1.0 to 10.3 ppm, median 1.86.
  - 151 lines with 2 or more draws strictly between day 0 and PFS, and 102 with 3 or more.
  - 189 of 202 patients have a PFS event (counted by a subagent).
  - RECIST sheet call counts: PD 266, SD 267, PR 128, CR 17.
  - Tumour-group draw counts.

No ctDNA value has been related to any outcome. The paper's results have not been read.
On 6 Dec 2026 the file was downloaded again only to record its hash; it was not opened.

## 1. Data
- **Source.** Zenodo record 17496736 (https://zenodo.org/records/17496736), file
  `SupplementaryTable2(3).xlsx`, 488,384 bytes, CC BY 4.0. sha256
  `cab6e7351801f90fadd5565734021697a545a432a69609eac476e5eb55a2a492` (md5
  `7e2a69d9080e88b7948e6d24238f1c2c`, matching Zenodo's checksum). Cite Garralda et al.,
  *Clin Cancer Res* 2025, doi 10.1158/1078-0432.CCR-25-2312. If the file's hash differs at
  run time, stop.
- **Unit.** A patient's **first evaluated treatment line** (`baseline == 1`). Later lines
  are excluded from the primary analysis, because their draws may overlap the earlier
  line's progression.
- **Draws.** `days_from_baseline`, `PPM`, `LOD (PPM)`, `detected`.
- **Baseline draw.** The last draw with day <= 0, or if there is none, the first draw
  with day <= 7. A line with no baseline draw is excluded from D0b only.
- **Progression.** `pfs_days` with `pfs_event == True` is radiological progression
  (RECIST 1.1). `pfs_event == False` is censoring at `pfs_days`.
- **Checks that stop the run.**
  - Stop if `pfs_days` differs between draws of one unit.
  - Stop if any unit has draws with day > `pfs_days` that the cohort rule would keep.
  - Report the excluded counts.
  - Confirm from the paper's methods, before running, that ctDNA results were not
    returned to clinicians. If they were, stop and report.

## 2. Prediction task (landmark, draw level)
Each **scoring draw** j is an on-treatment draw with day `t_j` in [21, `pfs_days`). The
score uses draws 0..j of that unit only.
- **Positive:** progression event within H = 84 days after `t_j`, that is
  `pfs_event` and `pfs_days - t_j <= 84`.
- **Negative:** `pfs_days - t_j > 84`, event or not.
- **Excluded:** censored within 84 days of `t_j`.
- **Why day 21 onward:** to skip the first-dose window. Early "persistence, not
  emergence" alarms are still possible after day 21. The "emerging resistance"
  subgroup in section 7 isolates the closest analogue to emerging resistance.

## 3. Observation model (shared by D1 and D2)
For draw i: `N_i = M / lod_i`, with M = 7 (as in the TRACERx prereg), and
`lambda_i = N_i f_i`.
- **Detected draw:** `y_i = log10(PPM_i)` is Gaussian with mean `log10 f_i` and variance
  `sigma^2 + 1 / (lambda_i (ln 10)^2)`. The second term is Poisson counting noise; sigma
  is biological and technical noise, because counts in the thousands make a pure Poisson
  model alarm on any 5% wiggle.
- **Non-detect:** left-censored, `log P(X <= M | lambda_i)` (Poisson CDF), as in CP-Q.
- **sigma:** fixed per split as `1.4826 * MAD` of `log10 PPM` differences between
  consecutive detected draws no more than 42 days apart. Only calibration-half units and
  only draws before day 21 are used, so it never sees outcomes or test data. Floor 0.05.

## 4. Detectors
- **D0, latest value (PRIMARY reference):** `log10 PPM_j` if detected, else
  `log10(lod_j / 2)`.
- **D1, nadir-relative trajectory GLR (PRIMARY):**
  1. Let k be the draw with the lowest `log10` value among draws 0..j-1. Non-detects
     enter at `log10(lod/2)`; ties go to the latest such draw.
  2. Set `f_nadir = max(10^value_k, 0.01 ppm)`.
  3. H0: `f_i = f_nadir` for all draws i in (k, j].
  4. H1(tau, r, A): `f_i = f_nadir` for `t_i < tau`, and
     `f_nadir + A exp(r (t_i - tau))` for `t_i >= tau`.
  5. tau ranges over draw days in (k, j]; r takes the values {0, ln2/120, ln2/60, ln2/30}
     per day; A takes 121 points on a log grid from 0.01 to 1e5 ppm.
  6. Score = `max(0, 2 (max ll1 - ll0))`.
  7. If j is the first draw after baseline, the nadir is the baseline draw. If no draw
     precedes j, the score is 0.
- **D0b, change from baseline (secondary reference):** `log10 PPM_j - log10 PPM_baseline`,
  using the same non-detect rule.
- **D2, flat-background GLR (secondary):** as D1 but with H0 `f_i = f0` for all draws,
  where f0 is the median per-unit MLE over calibration-half negative-only units. This
  replicates the CP-Q design the Mouhanna run showed was wrong, as a check that the
  nadir change is what matters.
- **D3, simple ratio to own nadir (key secondary):** `log10 PPM_j - value_k`, no model.
  If D1 does not beat D3, the model adds nothing over the rule a clinician can apply by
  eye, and the write-up says so.

## 5. Matched false-alarm rule, harness, primary endpoint
- **Weights.** Each draw is weighted by 1 over that unit's number of scoring draws of
  the same class, so every patient counts once among positives and once among negatives.
- **Threshold.** For each detector, the smallest score at which at most 10% of
  calibration-half negative draws alarm, using the weights above.
- **Alarm.** Score >= threshold at that draw.
- **Splits.** 200 random 50/50 splits by patient, numpy seed 2029.
- **Primary endpoint.** Paired difference in weighted **sensitivity among test-half
  positive draws** at the matched 10% false-alarm rate, **D1 minus D0**.
- **95% CI (the one quoted).** 1,000 patient bootstrap resamples, seed 2030. In each,
  take one random 50/50 split of the resampled patients, calibrate sigma, f0 and
  thresholds on one half, test on the other, and record the paired difference. Use the
  percentile interval.
- **Achieved FAR.** Report the test-half false-alarm rate for every detector. If a
  detector's test FAR differs from another's by more than 3 points, report it next to
  the result.

## 6. Decision rule (fixed now)
- **"D1 beats the latest value":** the bootstrap 95% CI lower bound is above 0.
- **"Non-inferior":** the lower bound is above -5 points.
- **"Loses":** the upper bound is below 0.
- **Otherwise:** "no detectable difference".
- **Power floor.** If fewer than 40 units contribute at least one positive scoring
  draw, the result is descriptive only and no verdict is drawn.
- **Secondary comparisons.** D1 vs D3, D1 vs D0b and D2 vs D0 use the same rule and are
  labelled secondary. A public claim of a "win" needs D1 > D0 by this rule, and the
  write-up must state D1 vs D3 and D1 vs D0b next to it.

## 7. Secondary endpoints
- **AUC.** Weighted time-dependent AUC of each detector over test-half scoring draws,
  with a paired bootstrap difference.
- **Patient-level early warning.** Among progressing units, the share with a first
  alarm at least 56 days before `pfs_days` at the same thresholds.
- **"Emerging resistance" subgroup.** Units with `pfs_days >= 180` (initial control for
  at least 6 months), scoring draws from day 84 onward only. This is the closest
  analogue to the Mouhanna re-emergence cases. It is small, so it is flagged as
  underpowered and reported with the same intervals.
- **Per-tumour-group results** for groups with 20 or more units: descriptive only.

## 8. Sensitivity analyses (not headline)
- H in {56, 112} days.
- sigma x0.5 and x2.
- M in {5, 9}.
- All treatment lines included.
- The authors' own split: calibrate on `analysis_cohort == Primary`, test once on
  `Validation`. This is the closest thing to an external test.
- Pseudoprogression units (`pseudoPD == Yes`) excluded.

## 9. Reporting
- Everything is reported whatever it shows. No constant changes after results are seen.
  If one must change (for example a bug), both results are reported.
- Every quoted number traces to a key in `results/vhio_nadir.json`.
- Attribution under CC BY 4.0 goes in the README and the write-up.

## 10. Replication plan, fixed now
If D1 beats D0 on VHIO, the same code, with constants unchanged, is run on:
- SChISM (Zenodo record 24842375, CC BY 4.0). It measures size-based total cfDNA with no LoD, so detected draws
  use only the Gaussian term with sigma calibrated as in section 3. The analyte differs, so
  this is labelled a transfer test.
- The first targeted-therapy cohort Span obtains (FLAURA/AURA3 serial plasma, the Graz
  HR+ CDK4/6 cohort, or a dbGaP or lab-request cohort).

A short addendum is committed before each run.
