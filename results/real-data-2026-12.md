# Span detector on real patients, December 2026

**Bottom line.** On every public real-patient dataset we could legally use, Span's
detector **ties** the standard per-draw ctDNA call at the same false-alarm rate. It
does not beat it anywhere. In the metastatic breast set, both lose to the simple
"rise from the patient's own nadir" rule the study authors used.

Everything below was pre-registered in `prereg/2026-12-tracerx-quantitative.md`. That
file was committed before any detector in it was run, and its amendment and addendum
were also committed before their runs (git log: `176a56b`, `e69756d`, `dfcb23f`).

## 1. What was tested

| | TRACERx (Part A and B) | Mouhanna 2025, PDM-MBC (Part C) |
|---|---|---|
| Setting | Resected early-stage NSCLC, post-op surveillance to relapse | HR+ metastatic breast, first-line AI + CDK4/6i, draws with each scan |
| Source, licence | Black et al., *Cell* 2025, Zenodo 10.5281/zenodo.14829518, CC BY 4.0 | Int J Cancer 2025, doi 10.1002/ijc.35292, Data S1, article CC BY 4.0 (supplement not named separately: confirm with Wiley before commercial use) |
| n | 350 patients, 131 relapsed, 2,183 draws | 24 patients, 13 progressed (PD), 11 did not |
| Status | Pre-specified endpoints, confirmatory-style | Descriptive only (fewer than 20 progressors; thresholds set in sample) |

**Detectors.**
- **Per-draw call ("snapshot")**: the reported level at each draw, as a lab report reads.
- **CP-Q (new, primary)**: a censored-Poisson likelihood-ratio detector. It uses the
  reported ppm when detected, treats non-detects as "below this draw's own LoD", and
  tests for a raised or rising tumour fraction against a background. This is the
  quantitative version the method's name promises; the September detector used only
  detect/non-detect.
- Secondary: CP-Q-full (also uses the assay's sub-LoD point estimates), snapshot+faint
  (counts p < 0.1 non-detects as low positives), sensitivity analyses (M = 5, 9;
  growth-only).

**Fairness rule.** Every detector's threshold is set so that at most 10% of patients
who never relapse (or never progress) ever alarm. Primary endpoint on TRACERx: share
of all relapsers flagged at least 84 days (12 weeks) before relapse.

## 2. Results

### TRACERx, primary (bootstrap 95% CI, 1,000 resamples)

| Detector | Early sensitivity (>= 84 d) | Difference vs per-draw call | Better / worse in resamples | Prereg verdict |
|---|---|---|---|---|
| Per-draw call | 52% [25-68] | reference | | |
| **CP-Q (primary)** | 52% [24-68] | **+0.0 pts [-6.2, +3.6]** | 21% / 42% | no detectable difference |
| CP-Q-full | 53% [25-71] | +0.0 [-5.4, +7.8] | 27% / 32% | no detectable difference |
| CP-Q, original prereg background | 38% [21-58] | -12.7 [-34.3, 0.0] | 1% / 75% | no detectable difference (by the letter); worse in 3 of 4 resamples |
| Snapshot+faint | 53% [25-70] | +0.0 [0.0, +7.0] | 12% / 2% | non-inferior |

Split intervals (200 splits, comparable with September): per-draw call 54% [34-65],
CP-Q 54% [33-63], difference +0.0 [-4.4, +3.0]. All detectors ran at a test
false-alarm rate of 9%, except the original-background CP-Q (6 to 7%).

- CP-Q misses the pre-registered non-inferiority margin (lower bound -6.2 vs -5), so we
  cannot even call it non-inferior.
- **Late emergers** (negative at the first two post-op draws; 226 patients, 37
  relapsed): CP-Q minus per-draw call 0.0 [-9.1, +6.7]. Underpowered.
- **Sensitivity analyses**: M = 5, M = 9 and growth-only all give exactly the CP-Q
  result.
- **Why it ties.** With the amended background (`f0` about 0 ppm, because most
  non-relapsers are never detected), a single called detection is overwhelming evidence.
  So CP-Q ranks patients almost exactly as "any detection, by size" does, which is the
  per-draw call. In this ultrasensitive assay the non-detects add almost nothing once
  the calls are known, and relapse signal is usually there from the first or second
  post-op draw (September finding: 72 of 81 early-caught relapses).
- **Deviation, reported.** The pre-registered pooled background came out at 33 ppm,
  set by a few persistently positive non-relapsers. It was replaced before any outcome
  run (Amendment 1). The original version was still run: it is worse (row 3).

### TRACERx, the faint-draw finding with intervals (post hoc, same data)

Unit: a non-detect draw, before any post-op detection and before relapse, that has a next draw.

| Draw | Next draw called detected | 95% CI |
|---|---|---|
| Faint (p 0.001-0.1) | 12 / 42 = 28.6% | 17.2-43.6% (Wilson) |
| Clean (p >= 0.1) | 18 / 1,483 = 1.2% | 0.8-1.9% (Wilson) |

- Risk ratio 23.5 [12.1, 47.6]; risk difference +27.4 pts [14.4, 40.7]. Both CIs come
  from a patient-cluster bootstrap with 2,000 resamples. Fisher p = 2e-12 at draw
  level, which is anti-conservative.
- First faint draw to first called detection: median 144 days (IQR 105-188, n = 14).
- **The catch.** Patients with a faint draw relapsed at 40% (18/45, CI 27-55%). The
  cohort rate is 37%. So a faint draw predicts the *next assay call*, not relapse.
  Counting faint draws as positives did not flag more relapses early (snapshot+faint,
  above).
- **Reconciliation with September (17/50 vs 28/1,599).** September counted every
  post-op draw in every patient: no exclusions, and draws after relapse were kept. The
  prereg cohort gives 12/42 vs 18/1,483. The September counts are reproduced exactly
  under the September definition. This was found on the same data it is tested on, so
  it is formalised, not confirmed.

### Metastatic HR+ breast on AI + CDK4/6i (Mouhanna 2025), descriptive

| Rule | Progressors flagged >= 8 wk before PD | False alarms (no PD) |
|---|---|---|
| Per-draw level, matched | 4 / 13 [13-58%] | 1 / 11 |
| CP-Q, matched | 4 / 13 [13-58%] | 1 / 11 |
| Study's own nadir-relative rise rule (their Table 4B) | 7 / 13 [29-77%] | 2 / 11 |

- **All 4 Span "early" flags fired on the day 28-31 draw.** That is ctDNA that had not
  yet cleared after starting therapy, not resistance emerging (patient 119's "748-day
  lead" is a day-30 draw followed by 20 months of undetectable ctDNA).
- Neither Span rule caught a single re-emergence ahead of PD. The study's rule caught
  re-emergence in 104 (168 d ahead), 107 (231 d), 113 (450 d) and 202 (108 d).
- **Lesson.** CP-Q's null is a flat background shared by all patients. On therapy, the
  right null is each patient's own nadir. That is a design change for a *new*
  pre-registered test, not a tweak of this one.
- **Data notes.** Tables 3 and 4B of the source disagree on the PD scan label for
  patients 123 and 207; we follow Table 3, the data table. Five draws with missing
  values were dropped and are named in `results/mouhanna_detect.json`. The PDF was
  parsed by text position and the parse was checked against the source: 11 of 13 PD
  time points match Table 4B, and the study rule's 7 early, 2 false rises match their
  Table 4C.

### Other public metastatic sets (searched 30 Nov)

Usable licence and per-draw data, not run:
- Darrigues 2021, *Breast Cancer Res*, palbociclib + fulvestrant, ddPCR, CC BY + CC0
  data. Only D0, D15, D30 and a progression draw, so there is no on-treatment
  monitoring window in which to measure lead.
- Chabon 2016, *Nat Commun*, rociletinib EGFR NSCLC, CAPP-Seq, CC BY. Only 8 to 9
  patients have 3 or more on-treatment draws.

Both are candidates for the nadir-relative follow-up.

Not usable:
- PALOMA-3 (data on request).
- PADA-1, SERENA-6, AURA3/FLAURA (no per-draw data under an open licence).
- Several CC BY-NC-ND papers.
- OncoTraj's sources (MSK-CHORD, GENIE BPC under DUAs, and no serial quantitative
  ctDNA).

## 3. Where Span wins, where it loses

- **Wins:** none demonstrated on real patients.
- **Ties:** CP-Q vs the per-draw call on TRACERx post-op MRD (primary endpoint), and on
  metastatic breast.
- **Loses:**
  - The September binary CP-BLG on TRACERx (-34 pts).
  - CP-Q with the original background spec (-12.7 pts).
  - Both Span rules vs the study's nadir-relative rule on metastatic breast (4/13 vs
    7/13, descriptive).

## 4. Headline numbers, each traced to a file

| Number | Meaning | File, key |
|---|---|---|
| 350 / 131 / 2,183 | TRACERx patients / relapsed / draws analysed | `results/tracerx_quant.json` `n_patients`, `n_relapsed`, `n_draws` |
| 54% [34-65] | per-draw call, early sensitivity at 10% FAR, 200 splits | `tracerx_quant.json` `part_a.splits.metrics.snapshot.early_sens` |
| +0.0 pts [-6.2, +3.6] | CP-Q minus per-draw call (tie) | `part_a.bootstrap.diff_early_vs_snapshot.CP-Q` |
| 12/42 (28.6%) vs 18/1,483 (1.2%) | faint vs clean non-detect, next draw positive | `part_b.faint`, `part_b.clean` |
| RR 23.5 [12.1, 47.6] | same, risk ratio, cluster bootstrap | `part_b.risk_ratio` |
| 144 days | median, first faint draw to first called detection (n = 14) | `part_b.patients_with_faint.days_first_faint_to_first_detection` |
| 24 / 13 | metastatic breast patients / progressors | `results/mouhanna_detect.json` `results.snapshot.n_prog` (13) + `n_non` (11) |

The faint-draw numbers are post hoc and need confirmation in an independent cohort.
The metastatic 4/13 flags all fired at day 28 and are persistence, not emergence.

## 5. Reproduce

```bash
make reproduce     # Parts A and B, about 5 min on a laptop CPU, then checks the numbers above
make quick         # same analysis with fewer resamples, about 1 min
make mouhanna      # Part C; needs the source PDF (data/mouhanna2025/README.md) and poppler
```
