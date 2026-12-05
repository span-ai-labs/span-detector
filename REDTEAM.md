# Red-team brief

We want this detector broken before anyone relies on it. This page says what is
frozen, where we expect it to fail, and how to tell us what you found.

## Get the result on screen

- Browser, nothing to install: [Open in Colab](https://colab.research.google.com/github/span-ai-labs/span-detector/blob/main/notebooks/redteam_tracerx.ipynb).
  The committed numbers show in seconds; one cell re-runs the analysis from raw draws.
- Laptop: `make reproduce` (about 5 minutes on CPU, then checks every headline number)
  or `make quick` (about 1 minute).

## What is frozen

Fixed in `prereg/2026-12-tracerx-quantitative.md` before any outcome run:

- Cohort: post-operative draws, synchronous primaries and R1/R2 margins excluded,
  relapsers keep draws strictly before relapse. 350 patients, 131 relapsed, 2,183 draws.
- Observation model: M = 7 expected mutant molecules at the limit of detection;
  detected draws use their level, non-detects are left-censored at their own LoD.
- Alternative: a raised or rising tumour fraction from some draw onward, over a fixed
  grid of onset times, four growth rates (flat, doubling every 120, 60, 30 days) and
  121 amplitudes.
- False-alarm rule: thresholds set so at most 10% of calibration-half non-relapsers
  ever alarm; tested on the other half (200 splits) and by bootstrap (1,000 resamples).
- Primary endpoint: share of all relapsers flagged at least 84 days before relapse.
- One amendment, made before the outcome run and reported: the background tumour
  fraction is the median of per-patient estimates, not the pooled estimate. Both are run.

If you change any of these, say which, because that is a new analysis rather than a
replication. New analyses are welcome; they just need to be labelled.

## Where we expect it to break

1. **Assay and site shift.** Everything here is one ultrasensitive
   assay with draws about 17 weeks apart, in resected early-stage lung cancer. A
   tumour-agnostic panel, a different LoD structure, denser draws, or a metastatic
   on-treatment setting may change the answer in either direction. What would you
   need to see to believe a result transfers?
2. **Endpoints.** A rising ctDNA signal and clinical failure are different events.
   Here the endpoint is relapse as recorded by the study; the faint-draw finding predicts the next
   assay call, not relapse. How should "biomarker rise" and "treatment failure" be
   defined and scored separately, and which should a validation be powered on?
3. **The false-alarm rule.** "At most 10% of non-relapsers ever alarm" over a
   patient's whole follow-up is one choice. Per-draw false-alarm rates, time-varying
   thresholds, or cost-weighted rules could rank the detectors differently.
4. **The faint-draw signal.** 12/42 vs 18/1,483 is post hoc on the data it is
   reported on. Is it an assay artefact (sub-LoD point estimates, background
   errors), a patient-level confounder, or real early biology?
5. **Leakage and calibration.** Thresholds are fit on one half and tested on the
   other; the background is re-estimated per split. Check that nothing from the test
   half reaches the threshold or the background.

## How to report

Open a GitHub issue titled `[red-team] <one line>` with: what you changed or tested,
the command, and the numbers you got. A failing case with a command we can run beats
a long argument. We will reply on the issue, and anything that changes a headline
number goes into the write-up with your name on it.
