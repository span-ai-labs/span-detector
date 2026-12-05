# Every target runs on a laptop CPU. No GPU, no network after `uv sync`, no training step.
.PHONY: setup reproduce quick check mouhanna synthetic

setup:            ## install pinned dependencies (uv.lock)
	uv sync

reproduce: setup  ## pre-registered TRACERx run (Parts A and B), about 5 min; rewrites results/tracerx_quant.json
	uv run python scripts/tracerx_quant.py
	@$(MAKE) --no-print-directory check

quick: setup      ## same analysis, fewer resamples (about 1 min); writes results/tracerx_quant_quick.json
	uv run python scripts/tracerx_quant.py --quick

check:            ## compare results/tracerx_quant.json with the committed headline numbers
	uv run python scripts/check_headline.py

mouhanna: setup   ## metastatic HR+ breast, descriptive; needs the source PDF (see data/mouhanna2025/README.md) and poppler
	uv run python scripts/mouhanna_parse.py
	uv run python scripts/mouhanna_detect.py

synthetic: setup  ## the synthetic benchmark from the paper (arXiv:2606.11876)
	cd src/span_detector && uv run python cpblg_aggregate.py indolent && uv run python cpblg_aggregate.py slow && uv run python cpblg_aggregate.py fast
