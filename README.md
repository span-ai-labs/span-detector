# Span detector: serial ctDNA change-point detection, tested on real patients

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/span-ai-labs/span-detector/blob/main/notebooks/redteam_tracerx.ipynb)

A transparent detector that reads a patient's ctDNA draws as a sequence, including
the non-detects, and alarms when tumour fraction starts to rise. It has no trained
parameters: every alarm traces back to the draws that caused it.

This repo holds the method, a pre-registered test on 350 real patients, and
everything needed to break it. **Reviewers: start with [REDTEAM.md](REDTEAM.md).**

## Result on real patients (pre-registered)

TRACERx post-operative ctDNA (Black et al., *Cell* 2025; CC BY 4.0, bundled):
350 patients with resected NSCLC, 131 relapsed, 2,183 draws. Every detector's
threshold is set so at most 10% of non-relapsers ever alarm. Primary endpoint:
share of all relapsers flagged at least 12 weeks before relapse.

| Detector | Early sensitivity | Difference vs per-draw call |
|---|---|---|
| Per-draw call (how a lab report reads) | 54% [34, 65] | reference |
| **CP-Q** (censored-Poisson GLR, primary) | 54% [33, 63] | **+0.0 points [-6.2, +3.6]** |
| CP-BLG, binary version in the preprint (Sep 2026) | 21% [10, 30] | -34 points [-49, -9] |

**CP-Q ties the per-draw call. It does not beat it.** The binary detector from the
preprint loses on real data: this assay's sparse draws and early signal do not fit
the dense-sampling regime it was designed for (`results/tracerx_realdata.md`).

One post hoc finding stands out. A faint, below-threshold draw (assay p between
0.001 and 0.1) made the next draw far more likely to be called positive: 12/42
(28.6%) vs 18/1,483 (1.2%), risk ratio 23.5 [12.1, 47.6], a median 144 days
before the first called detection. It predicts the next assay call, not relapse,
and it was found on the data it is reported on. It needs an independent cohort.

A descriptive run on metastatic HR+ breast cancer on CDK4/6 therapy (Mouhanna et
al., 2025; 24 patients) also ties, and both detectors lose to the study's own
nadir-relative rule. Full write-up: [`results/real-data-2026-12.md`](results/real-data-2026-12.md).

### How this was pre-registered

`prereg/2026-12-tracerx-quantitative.md` fixed the detector, its constants, the
cohort, the false-alarm rule and the decision thresholds before any of it was run
against outcomes. Its git history is the timestamp: the pre-registration
(`176a56b`) and its one amendment (`e69756d`) precede the analysis commit
(`c6116f2`). The file also lists what we had already seen in this dataset, and the
write-up reports every deviation, including the version that did worse.

## Reproduce

```bash
git clone https://github.com/span-ai-labs/span-detector && cd span-detector
make reproduce   # pinned env via uv, then the full run (~5 min CPU) and a check of every headline number
make quick       # same analysis, fewer resamples, ~1 min
```

No GPU, no network after install, no training step. Without `make` or `uv`:
`pip install -r requirements.txt && python scripts/tracerx_quant.py && python scripts/check_headline.py`.

Or run it in the browser: the Colab badge above.

## The method in one paragraph

A non-detect on a liquid biopsy is not a zero. It says the tumour fraction is below
that draw's limit of detection. CP-Q models each draw as a Poisson count of mutant
molecules: detected draws contribute their level, non-detects contribute "below this
draw's LoD" (a left-censored likelihood), so a non-detect from a sensitive draw is
strong evidence and one from an insensitive draw is weak. A generalised likelihood
ratio tests "flat background" against "raised or rising from some draw onward", over
a fixed grid of onset times, growth rates and amplitudes. The alarm threshold is
calibrated to a matched false-alarm rate. Code: `scripts/tracerx_quant.py`
(real data) and `src/span_detector/cpblg.py` (the binary version in the preprint).

## Synthetic benchmark (from the preprint)

The preprint, arXiv:2606.11876 (`paper/span_cpblg.pdf`), reports the binary
detector on **simulated** metastatic HR+ breast trajectories calibrated to published
emergence rates (PADA-1, TRACERx, ESR1). In the indolent regime (resistance dwells near the LoD for months), at a matched
10% false-alarm rate, it caught 34% ± 4% of progressions vs 15% ± 1% for the
per-draw call (5 seeds). The gain shrinks as clones emerge faster, and a
slope-CUSUM ablation ties the per-draw call. These are simulation results only; the
real-data section above is what the method has shown on patients.

`make synthetic` regenerates them.

## Layout

```
REDTEAM.md                  what to attack, and how to report it
prereg/                     the pre-registration (read before the results)
scripts/tracerx_quant.py    CP-Q on TRACERx, Parts A (detection race) and B (faint draws)
scripts/tracerx_realdata.py cohort builder and the Sep 2026 binary-detector run
scripts/check_headline.py   compares a run with the committed headline numbers
scripts/mouhanna_*.py       metastatic breast, descriptive (needs the source PDF)
src/span_detector/          the binary CP-BLG detector, simulator and synthetic benchmark
data/tracerx/               TRACERx per-draw table, unmodified, CC BY 4.0
results/                    every number above, as JSON, with stdout logs
notebooks/                  the Colab walkthrough
paper/                      the preprint and its LaTeX source
```

## Data and licences

- TRACERx: Black et al., *Cell* 2025, Zenodo 10.5281/zenodo.14829518, CC BY 4.0.
  Attribution: the TRACERx Consortium.
- Mouhanna et al., *Int J Cancer* 2025, doi 10.1002/ijc.35292. The supplement is
  not redistributed; see `data/mouhanna2025/README.md`.
- GBSG-2 and PBC2: public survival datasets, used for the backbone sanity checks.
- Code: MIT.
