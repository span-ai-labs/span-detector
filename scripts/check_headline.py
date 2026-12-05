"""Check a TRACERx run against the headline numbers in README.md and REDTEAM.md.

Usage: python scripts/check_headline.py [results/tracerx_quant.json]

Exits 1 if any headline number moved. The expected values are the ones committed
with the pre-registered run of 2026-11-30 (commit c6116f2).
"""
from __future__ import annotations
import json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results", "tracerx_quant.json")
d = json.load(open(path))
a, b = d["part_a"], d["part_b"]
diff = a["bootstrap"]["diff_early_vs_snapshot"]["CP-Q"]

checks = [
    ("patients", d["n_patients"], 350),
    ("relapsed", d["n_relapsed"], 131),
    ("draws", d["n_draws"], 2183),
    ("CP-Q minus per-draw call, points", round(100 * diff["median"], 1), 0.0),
    ("  95% CI low", round(100 * diff["lo"], 1), -6.2),
    ("  95% CI high", round(100 * diff["hi"], 1), 3.6),
    ("per-draw early sensitivity, %", round(100 * a["splits"]["metrics"]["snapshot"]["early_sens"]["median"]), 54),
    ("faint draws, next positive", f'{b["faint"]["k"]}/{b["faint"]["n"]}', "12/42"),
    ("clean draws, next positive", f'{b["clean"]["k"]}/{b["clean"]["n"]}', "18/1483"),
    ("risk ratio", round(b["risk_ratio"]["point"], 1), 23.5),
    ("median days, faint to first call",
     b["patients_with_faint"]["days_first_faint_to_first_detection"]["median"], 143.5),
]

bad = 0
for name, got, want in checks:
    ok = got == want
    bad += not ok
    print(f"{'ok  ' if ok else 'DIFF'} {name:38s} {got!s:>10}  (expected {want})")
print("\nAll headline numbers reproduced." if not bad else f"\n{bad} number(s) differ from the committed run.")
sys.exit(1 if bad else 0)
