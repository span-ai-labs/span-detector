"""
mouhanna_detect.py
==================
Implements Addendum C1 of prereg/2026-12-tracerx-quantitative.md on Mouhanna et al.,
Int J Cancer 2025 (PDM-MBC; HR+ MBC on AI + CDK4/6i; CC BY 4.0). DESCRIPTIVE ONLY:
13 progressors, thresholds calibrated in sample.

Input: results/mouhanna_draws.csv (from scripts/mouhanna_parse.py).
Run:   /usr/local/bin/python3 scripts/mouhanna_detect.py
"""
from __future__ import annotations
import csv, json, os, sys
from collections import defaultdict
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from tracerx_quant import wilson, R_GRID  # noqa: E402

IN = os.path.join(ROOT, "results", "mouhanna_draws.csv")
OUT = os.path.join(ROOT, "results", "mouhanna_detect.json")
A_GRID = np.logspace(-2, 5, 121)
F0_GRID = np.logspace(-4, 2, 601)
EARLY, FAR, DAY_MIN = 56, 0.10, 28
# The paper's own "ctDNA rise" time points (Supplementary Table 4B, original criteria)
PAPER_RISE = {"104": "Scan 3", "107": "Scan 7", "110": "Scan 4", "113": "Scan 7", "114": "Scan 1",
              "115": "Scan 4b", "118": "Scan 1", "119": "Scan 8", "123": "Scan 2", "125": "Scan 4",
              "202": "Scan 3b", "205": "Scan 1", "206": "Scan 4", "207": "C2d1"}


def load():
    by = defaultdict(list)
    for r in csv.DictReader(open(IN)):
        by[r["patient"]].append(r)
    pts, notes = [], {}
    for pid, rows in by.items():
        pd_day = next((float(r["day"]) for r in rows if r["imaging"].startswith("PD")), None)
        nd_patient = rows[0]["n_mut"] == "0"            # "ctDNA ND": no tracked mutation found
        d = []
        for r in rows:
            if not r["day"] or float(r["day"]) < DAY_MIN:
                continue
            if pd_day is not None and float(r["day"]) > pd_day:
                continue
            if not r["plasma_ml"] or (not r["total_ctdna"] and not nd_patient):
                notes.setdefault(pid, []).append(f"{r['col']} dropped (value missing)")
                continue
            d.append((float(r["day"]), float(r["plasma_ml"]),
                      0.0 if nd_patient else float(r["total_ctdna"]), r["col"]))
        pts.append(dict(pid=pid, prog=pd_day is not None, pd_day=pd_day,
                        day=np.array([x[0] for x in d]), ml=np.array([x[1] for x in d]),
                        val=np.array([x[2] for x in d]), col=[x[3] for x in d]))
    return pts, notes


def ll(f, p):
    lam = np.maximum(f * p["ml"], 1e-12); x = p["val"] * p["ml"]
    return x * np.log(lam) - lam


def f0_median(pts):
    return float(np.median([F0_GRID[np.argmax(ll(F0_GRID[:, None], p).sum(1))] for p in pts]))


def cpq(p, f0):
    t = p["day"]; ll0 = ll(np.array(f0), p)
    dt = t[None, :] - t[:, None]; on = dt >= 0
    g = np.exp(np.clip(R_GRID[None, :, None] * np.maximum(dt, 0)[:, None, :], 0, 50))
    f = f0 + A_GRID[None, None, :, None] * g[:, :, None, :]
    l1 = np.where(on[:, None, None, :], ll(f, p), ll0)
    d = np.where(on[:, None, None, :], np.cumsum(l1 - ll0, axis=-1), -np.inf)
    return np.maximum(0.0, 2 * d.max(axis=(0, 1, 2)))


def calibrate(peaks):
    """Smallest value with <= FAR of non-progressors ever alarming (literal prereg)."""
    peaks = np.sort(np.asarray(peaks))[::-1]
    k = int(np.floor(FAR * len(peaks)))                   # alarms allowed
    return float(np.nextafter(peaks[k], np.inf)) if peaks[k] > 0 else float(np.nextafter(0, 1))


def run(pts, scores):
    non = [p for p in pts if not p["prog"]]
    thr = calibrate([scores[p["pid"]].max() if len(scores[p["pid"]]) else 0 for p in non])
    per = {}
    for p in pts:
        s = scores[p["pid"]]; hit = np.where(s >= thr)[0]
        per[p["pid"]] = dict(alarm_col=p["col"][hit[0]] if len(hit) else None,
                             alarm_day=float(p["day"][hit[0]]) if len(hit) else None)
        if p["prog"]:
            per[p["pid"]]["lead_d"] = float(p["pd_day"] - p["day"][hit[0]]) if len(hit) else None
    prog = [p for p in pts if p["prog"]]
    early = sum(1 for p in prog if (per[p["pid"]].get("lead_d") or -1) >= EARLY)
    anyl = sum(1 for p in prog if per[p["pid"]].get("lead_d") is not None)
    fa = sum(1 for p in non if per[p["pid"]]["alarm_day"] is not None)
    return dict(threshold=thr, early=early, any=anyl, n_prog=len(prog), false_alarms=fa, n_non=len(non),
                early_sens=early / len(prog), early_wilson95=wilson(early, len(prog)),
                far=fa / len(non), per_patient=per)


def main():
    pts, notes = load()
    non = [p for p in pts if not p["prog"]]
    f0 = f0_median(non)
    res = {"snapshot": run(pts, {p["pid"]: p["val"].copy() for p in pts}),
           "CP-Q": run(pts, {p["pid"]: cpq(p, f0) for p in pts})}
    # the paper's own rule, read from its Table 4B (it used all draws incl. pre-treatment nadir)
    day_of = {(r["patient"], r["col"]): float(r["day"]) for r in csv.DictReader(open(IN)) if r["day"]}
    pr = {}
    for p in pts:
        c = PAPER_RISE.get(p["pid"])
        d = day_of.get((p["pid"], c)) if c else None
        pr[p["pid"]] = dict(rise_col=c, rise_day=d,
                            lead_d=(p["pd_day"] - d) if (p["prog"] and d is not None) else None)
    prog = [p for p in pts if p["prog"]]
    pe = sum(1 for p in prog if (pr[p["pid"]]["lead_d"] or -1) >= EARLY)
    res["paper rule (Table 4B, as published)"] = dict(
        early=pe, n_prog=len(prog), early_sens=pe / len(prog), early_wilson95=wilson(pe, len(prog)),
        false_alarms=sum(1 for p in non if pr[p["pid"]]["rise_day"] is not None), n_non=len(non),
        per_patient=pr, note="123's rise is listed at 'Scan 2', a column the parsed table does not show")
    print(f"{len(pts)} patients, {len(prog)} progressors, {len(non)} without PD; f0 = {f0:.3g} molecules/mL")
    for n, r in res.items():
        print(f"  {n:38s} early (>= {EARLY} d) {r['early']}/{r['n_prog']} "
              f"[{r['early_wilson95'][0]:.0%}-{r['early_wilson95'][1]:.0%}]  "
              f"false alarms {r['false_alarms']}/{r['n_non']}")
    for p in prog:
        print(f"   {p['pid']} PD d{p['pd_day']:.0f}: snapshot lead {res['snapshot']['per_patient'][p['pid']].get('lead_d')}, "
              f"CP-Q lead {res['CP-Q']['per_patient'][p['pid']].get('lead_d')}, paper {pr[p['pid']]['lead_d']}")
    json.dump(dict(prereg="prereg/2026-12-tracerx-quantitative.md, Addendum C1",
                   source="Mouhanna et al., Int J Cancer 2025, doi 10.1002/ijc.35292, Data S1 Table 3 (CC BY 4.0)",
                   descriptive_only=True, f0=f0, parse_notes=notes, results=res),
              open(OUT, "w"), indent=2)
    print(f"parse notes: {notes}\nsaved -> {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
