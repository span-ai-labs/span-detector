# Pre-registration: quantitative censored-Poisson detector on TRACERx, and the faint-draw finding

Written and committed 2026-11-30, before any detector in this file was run against
outcomes. The commit that adds this file is the timestamp. Analysis code written
afterwards must implement exactly this; any deviation is listed in the write-up as
a deviation.

## What the analyst had already seen (this is not a blind analysis)

- The September 2026 result on the same data (`results/tracerx_realdata.md`): the
  published binary CP-BLG detector lost to the per-draw call (early sensitivity 21%
  vs 54% at a matched 10% false-alarm rate), and the post-hoc faint-draw addendum
  (17/50 vs 28/1,599).
- The structure of the table, but not its relation to outcome for any new rule:
  detection is called at p < 0.001; non-detects carry a sub-LoD ppm point estimate
  (839 of 2,102 non-detect draws have ppm > 0); `ppm / lod_ppm` is always a ratio
  of small integers with denominators up to about 9, which suggests the LoD sits at
  roughly 5 to 9 mutant molecules and that ppm is proportional to a molecule count.

So the dataset is not new to us. What is pre-registered is the new detector, its
constants and the decision rule, fixed before its results exist.

## Part A. Quantitative detector vs the per-draw call

### Cohort
Identical to `scripts/tracerx_realdata.py` `load()`: post-operative draws only,
synchronous primaries and R1/R2 margins excluded, relapsers keep draws strictly
before relapse (`updated_lung_event_time`). Expected: 350 patients, 131 relapsed,
2,183 draws. If the count differs, stop and report why.

### Observation model (shared by D1 and D2)
For draw j with limit of detection `lod_j` (ppm) and tumour fraction `f_j` (ppm):

- effective molecules per ppm: `N_j = M / lod_j`, with **M = 7** (a tumour fraction
  equal to the LoD yields 7 expected mutant molecules). M is a modelling constant,
  not fitted.
- expected mutant count `lambda_j = N_j * f_j`.
- detected draw: pseudo-count `x_j = N_j * ppm_j`; log-likelihood uses the Poisson
  kernel `x log(lambda) - lambda` (continuous x).
- non-detected draw (D1): left-censored, `log P(X <= M | lambda_j)` (Poisson CDF).
  The draw contributes only "below this draw's LoD", so a high-LoD non-detect is
  weak evidence and a low-LoD non-detect is strong evidence.

### Hypotheses and score
- H0: `f_j = f0` for all draws. `f0` is the pooled MLE under the same likelihood
  over the **calibration-half non-relapsers' draws only**, re-estimated in every
  split (so the test half never informs it).
- H1(tau, r, A): `f_j = f0` for `t_j < tau`; `f_j = f0 + A * exp(r (t_j - tau))` for
  `t_j >= tau`. tau ranges over the draw days in the prefix (so "raised from the
  first draw" is allowed), `r` in {0, ln2/120, ln2/60, ln2/30} per day (flat, and
  doubling every 120, 60, 30 days), `A` on a log grid from 0.01 to 1e5 ppm
  (121 points).
- Score at draw j = `max(0, 2 (max over tau, r, A of ll1 - ll0))`, using draws 0..j
  only. Defined from the first draw (no 3-draw minimum).

### Detectors
- **D0 snapshot** (reference, unchanged from September): reported ppm if detected,
  else 0.
- **D1 CP-Q** (PRIMARY): the censored-Poisson GLR above. Inputs are exactly what a
  clinical report carries: ppm when detected, "not detected" otherwise, and the
  per-draw LoD.
- **D2 CP-Q-full** (secondary): same, but every non-detect enters as an observed
  pseudo-count `N_j * ppm_j` (zero when ppm = 0) instead of being censored. Uses
  the assay's internal sub-LoD point estimates, which a clinical report usually does
  not show.
- **D3 snapshot+faint** (secondary): score = ppm if detected or if the non-detect has
  p < 0.1 (bins `[0.001,0.01)` and `[0.01,0.1)`), else 0.

### Harness (identical to September)
Threshold = smallest score with <= 10% of calibration-half non-relapsers ever
alarming. Alarm = first draw with score >= threshold. 200 random 50/50 splits by
patient, numpy seed 2026.

### Primary endpoint
Paired difference in **early sensitivity** (alarm >= 84 days before relapse, over
all test-half relapsers), D1 minus D0.

### Intervals
1. Split interval (comparable with September): median and 2.5 to 97.5 percentile
   over the 200 splits. This reflects split variability only; it is not a CI.
2. **95% CI (the one we quote)**: 1,000 patient bootstrap resamples (with
   replacement, seed 2027); in each, one random 50/50 split by resampled patient,
   calibrate, test, record the paired difference; percentile interval.

### Decision rule (fixed now)
- "D1 beats the per-draw call": lower bound of the bootstrap 95% CI > 0.
- "D1 is non-inferior": lower bound > -5 points.
- "D1 loses": upper bound < 0.
- Otherwise: "no detectable difference".
The same rule applies to D2 and D3 as secondary comparisons, labelled secondary.

### Secondary endpoints
Any-lead sensitivity, median lead among flagged relapsers (never a headline: it is
computed only over caught cases), achieved test FAR, and early sensitivity in the
subgroup negative at their first two post-op draws ("late emergers", closest to the
design idea; small, reported with the same intervals and flagged underpowered).

### Sensitivity analyses (not headline)
M in {5, 9}; r grid without 0 (pure growth, closest to the published change-point
idea).

## Part B. The faint-draw finding, formalised

This finding was discovered post hoc on this same data. Formalising it here gives
it honest intervals; it cannot confirm it. Confirmation needs an independent cohort.

- Unit: a post-op, pre-relapse non-detect draw in a patient with no earlier post-op
  detection, that has a following draw in the same series.
- Exposure: faint (p < 0.1) vs clean (p >= 0.1).
- Outcome: the following draw is called detected.
- Report: counts; Wilson 95% CI per proportion; risk difference and risk ratio with
  a 95% CI from 2,000 patient-cluster bootstrap resamples (seed 2028), because draws
  within a patient are not independent; Fisher exact p (draw level, noted as
  anti-conservative).
- Patient level: among patients with at least one faint pre-first-detection draw,
  the share who relapsed (Wilson CI), and days from the first faint draw to first
  called detection and to relapse (median, IQR).
- If the recomputed counts differ from 17/50 and 28/1,599, report both and why.

## Part C. Metastatic on-therapy data, if a usable public set is found

Only data whose licence allows commercial analysis (CC-BY, CC0, public domain). For
each dataset a short addendum is committed before running, fixing the cohort and
outcome. Default endpoints, unless the addendum says why they cannot apply:
the same D0 and D1 (D1 with LoD taken from the paper, or a fixed assay LoD if no
per-draw LoD exists, stated), threshold calibrated to <= 10% false alarms among
patients without progression in follow-up (or, if nearly all progress, among draws
more than 26 weeks before progression, stated), primary endpoint = share of
progressors flagged >= 8 weeks before radiological progression, patient-bootstrap
95% CI. With fewer than 20 progressors the result is descriptive only.

## Reporting
Everything is reported whatever it shows. No constant in this file is changed after
results are seen; if one has to change (for example a bug), the original and the
changed result are both reported.

## Amendment 1 (2026-11-30, before any detector in this file was run against outcomes)

While testing the code on the full cohort's non-relapsers (no outcome comparison
involved), the pre-registered pooled MLE of `f0` came out at 33 ppm (censored
model) and 32 ppm (full model). A constant-fraction Poisson MLE is a weighted mean
of ppm, so a handful of non-relapsers with persistently high ppm set the
"background" for everyone, far above most LoDs (median 1.7 ppm). That makes H0 an
incoherent description of "no tumour signal": most low-level detections would score
as *below* background.

Change, fixed now: `f0` = the **median of per-patient MLEs** over the
calibration-half non-relapsers (floor 1e-4 ppm, the grid minimum). On the full
non-relapser set this is 1e-4 ppm for the censored model (most non-relapsers are
never detected) and 0.17 ppm for the full model. Everything else is unchanged.

Both versions are run and reported. The amended `f0` is the primary D1 and D2;
the original pooled `f0` is reported alongside as "original spec". The decision
rule is applied to both, and the write-up says which one any quoted number uses.

## Addendum C1 (2026-11-30): Mouhanna et al., Int J Cancer 2025 (PDM-MBC)

Written before running any detector on this dataset. Seen so far: the dataset's
structure and, while checking that the PDF parses, the first three patient blocks
(101, 104, 107) including their imaging results.

- Data: Supplementary Data S1 (PDF), Table 3, doi 10.1002/ijc.35292. HR+ MBC, first-
  line aromatase inhibitor + CDK4/6 inhibitor, personalised SiMSen-Seq panels.
  Licence: article published under CC BY 4.0 (article-level statement; the
  supplement is not named separately, so written confirmation from Wiley is needed
  before any commercial use beyond method validation). Copy and sha256 in
  `data/mouhanna2025/`.
- Parsed per draw: day from C1d1, plasma mL, total ctDNA molecules/mL, imaging result.
  Column assignment by text position; every patient block is checked by eye against
  the PDF text and any patient that cannot be parsed unambiguously is excluded and
  named.
- Cohort: draws on day >= 28 (after the early-response window); progression = day of
  the first scan read PD; progressors keep draws on or before that day (the PD-day
  draw counts, with lead 0). Non-progressors = no PD scan in the table.
- Observation: pseudo-count `x = molecules/mL * plasma mL`, Poisson with exposure =
  plasma mL; no LoD censoring (the assay reports molecule counts directly, so D1 here
  is the "full" variant). H0 `f0` = median per-patient MLE among non-progressors.
  H1, grids and score as in Part A (r per day as above; A grid 0.01 to 1e5 molecules/mL).
- D0 = total molecules/mL at the draw. Thresholds for D0 and D1: smallest value with
  <= 10% of non-progressors alarming, calibrated **in sample** (no held-out half is
  possible at this size; optimistic for both detectors equally).
- Endpoints: share of progressors flagged >= 56 days (8 weeks) before the PD scan
  (Wilson 95% CI), any-lead share, per-patient leads, D1 minus D0 paired, achieved
  false-alarm rate. Fewer than 20 progressors, so descriptive only: no "beats" or
  "loses" verdict is drawn from it.
