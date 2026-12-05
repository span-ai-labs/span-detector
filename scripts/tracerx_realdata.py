"""
tracerx_realdata.py
===================
First REAL-patient test of the Span detector (CP-BLG), on the public TRACERx
per-draw ctDNA table deposited with Black et al., Cell 2025
("Longitudinal ultrasensitive ctDNA monitoring for high-resolution lung cancer
risk prediction"). Zenodo record 17488505, DOI 10.5281/zenodo.14829518,
CC-BY 4.0, file MRDv6.tsv (sha256 8cbe9945...8c8e).

PRE-SPECIFIED PLAN (written before any detector was run on this data)
---------------------------------------------------------------------
Setting   Early-stage resected NSCLC, post-operative surveillance to relapse.
          This is NOT the setting the detector was simulated in (metastatic
          HR+/HER2- breast on therapy). It tests transfer, not the original claim.
Cohort    Post-operative draws only (sample day > surgery day). Exclude
          synchronous primaries and R1/R2 margins (mirrors the paper's
          longitudinal cohort). Relapsers keep only draws strictly before relapse.
Outcome   Relapse = updated_lung_event_event == 1 at updated_lung_event_time
          (days from registration, same clock as the draws).
Detectors (all judged at a matched false-alarm rate, same harness):
  snapshot      latest reported ppm, non-detects = 0 (a report read one draw at
                a time). Any threshold > 0 = the paper's "ctDNA detected" rule.
  slope-CUSUM   ablation from the paper: Page CUSUM on ppm, non-detect -> LoD/2.
  CP-BLG        the published detector, unchanged: GLR on the binary detection
                sequence, background p0 = 0.06, rise grid per week, needs >= 3 draws.
  CP-BLG-faint  SECONDARY: same detector, but a draw counts as a detection if its
                p-value < 0.1 (uses the sub-threshold draws the call discards).
Calibration  Threshold = smallest score value such that <= 10% of calibration
          non-relapsers ever alarm. Alarm = first draw whose score >= threshold.
Metrics   Early sensitivity = relapsers alarmed >= 84 days (12 wk) before relapse,
          over ALL relapsers (fixed denominator). Also any-lead sensitivity,
          median lead, and the achieved false-alarm rate on the test half.
Splits    200 random 50/50 calibration/test splits by patient; report median and
          2.5-97.5 percentile of each metric and of the paired CP-BLG minus
          snapshot difference in early sensitivity.
Reporting Whatever comes out, including a null or a loss, goes in the results.

Run:  python scripts/tracerx_realdata.py
"""
from __future__ import annotations
import csv, json, os, sys
from collections import defaultdict
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src", "span_detector"))
import cpblg as C  # noqa: E402  (published detector, unmodified)

DATA = os.path.join(ROOT, "data", "tracerx", "MRDv6.tsv")
OUT = os.path.join(ROOT, "results", "tracerx_realdata.json")
TARGET_FAR = 0.10
EARLY_DAYS = 84
N_SPLITS = 200
P0 = 0.06


def load():
    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    by = defaultdict(list)
    for r in rows:
        by[r["patient_id"]].append(r)
    pts, excl = [], defaultdict(int)
    for pid, v in by.items():
        h = v[0]
        if h["sync_primary_flag"] == "TRUE":
            excl["synchronous primary"] += 1; continue
        if h["margin"] != "R0":
            excl["R1/R2 margin"] += 1; continue
        surg = int(h["day_registration_surgery"])
        relapse = h["updated_lung_event_event"] == "1"
        t_ev = float(h["updated_lung_event_time"])
        draws = []
        for r in v:
            d = int(r["day_registration_sample"])
            if d <= surg:
                continue
            if relapse and d >= t_ev:
                continue
            ppm = float(r["ppm"]); lod = float(r["lod_ppm"])
            det = r["ctDNA_detection"] == "TRUE"
            faint = r["ctDNA_pval_bin"] in ("<0.001", "[0.001,0.01)", "[0.01,0.1)")
            draws.append((d, ppm if det else 0.0, lod, det, faint))
        draws.sort()
        if not draws:
            excl["no usable post-op draw"] += 1; continue
        pts.append(dict(pid=pid, relapse=relapse, t_ev=t_ev,
                        day=np.array([x[0] for x in draws], float),
                        ppm=np.array([x[1] for x in draws]),
                        lod=np.array([x[2] for x in draws]),
                        det=np.array([x[3] for x in draws], float),
                        faint=np.array([x[4] for x in draws], float)))
    return pts, dict(excl)


# ---- score paths: score[j] uses draws 0..j only (no look-ahead) -------------
def snapshot(p):
    return p["ppm"].copy()


def slope_cusum(p):
    y = np.where(p["ppm"] > 0, p["ppm"], 0.5 * p["lod"])
    out = np.zeros(len(y)); c = peak = 0.0
    for j in range(1, len(y)):
        c = max(0.0, c + (y[j] - y[j - 1])); peak = max(peak, c); out[j] = peak
    return out


def _cpblg(p, key):
    wk = p["day"] / 7.0; d = p[key]
    out = np.zeros(len(d))
    for j in range(2, len(d)):
        out[j] = C.channel_glr(wk[:j + 1], d[:j + 1], P0)[0]
    return out


DETECTORS = {
    "snapshot": snapshot,
    "slope-CUSUM": slope_cusum,
    "CP-BLG": lambda p: _cpblg(p, "det"),
    "CP-BLG-faint": lambda p: _cpblg(p, "faint"),
}


def calibrate(peaks):
    """Smallest candidate threshold with FAR <= target (ties handled exactly)."""
    peaks = np.asarray(peaks)
    for thr in np.unique(peaks[peaks > 0]):
        if np.mean(peaks >= thr) <= TARGET_FAR:
            return float(thr)
    return np.inf


def evaluate(test, scores, thr):
    n_rel = early = anyl = 0; leads = []; fa = n_non = 0
    for p in test:
        s = scores[p["pid"]]
        hit = np.where(s >= thr)[0]
        if p["relapse"]:
            n_rel += 1
            if len(hit):
                lead = p["t_ev"] - p["day"][hit[0]]
                anyl += 1; leads.append(lead)
                early += lead >= EARLY_DAYS
        else:
            n_non += 1; fa += bool(len(hit))
    return dict(early_sens=early / n_rel, any_sens=anyl / n_rel,
                median_lead_d=float(np.median(leads)) if leads else np.nan,
                test_far=fa / n_non)


def main():
    pts, excl = load()
    rel = [p for p in pts if p["relapse"]]
    print(f"cohort: {len(pts)} patients ({len(rel)} relapsed), "
          f"{sum(len(p['day']) for p in pts)} post-op pre-relapse draws; excluded {excl}")
    scores = {name: {p["pid"]: f(p) for p in pts} for name, f in DETECTORS.items()}

    rng = np.random.default_rng(2026)
    res = {k: defaultdict(list) for k in DETECTORS}
    diff = defaultdict(list)
    for _ in range(N_SPLITS):
        idx = rng.permutation(len(pts)); cut = len(pts) // 2
        cal = [pts[i] for i in idx[:cut]]; test = [pts[i] for i in idx[cut:]]
        split = {}
        for name in DETECTORS:
            thr = calibrate([scores[name][p["pid"]].max() for p in cal if not p["relapse"]])
            m = evaluate(test, scores[name], thr); m["threshold"] = thr
            split[name] = m
            for k, v in m.items():
                res[name][k].append(v)
        for name in ("CP-BLG", "CP-BLG-faint", "slope-CUSUM"):
            diff[name].append(split[name]["early_sens"] - split["snapshot"]["early_sens"])

    def summ(x):
        x = np.asarray(x, float); x = x[np.isfinite(x)]
        return dict(median=float(np.median(x)), lo=float(np.percentile(x, 2.5)),
                    hi=float(np.percentile(x, 97.5)))

    summary = {n: {k: summ(v) for k, v in d.items()} for n, d in res.items()}
    dsum = {n: summ(v) | {"frac_splits_better": float(np.mean(np.asarray(v) > 0)),
                          "frac_splits_worse": float(np.mean(np.asarray(v) < 0))}
            for n, v in diff.items()}

    # descriptive: the paper's native rule (any detection) on the full cohort
    non = [p for p in pts if not p["relapse"]]
    native = dict(
        far=float(np.mean([p["det"].any() for p in non])),
        any_sens=float(np.mean([p["det"].any() for p in rel])),
        early_sens=float(np.mean([p["det"].any() and
                                  (p["t_ev"] - p["day"][np.argmax(p["det"] > 0)]) >= EARLY_DAYS
                                  for p in rel])))

    print(f"\nmatched FAR target {TARGET_FAR:.0%}, early = >= {EARLY_DAYS} d before relapse, "
          f"{N_SPLITS} splits (median [2.5-97.5%])")
    for n, s in summary.items():
        print(f"  {n:13s} early {s['early_sens']['median']:.0%} "
              f"[{s['early_sens']['lo']:.0%}-{s['early_sens']['hi']:.0%}]  "
              f"any {s['any_sens']['median']:.0%}  lead {s['median_lead_d']['median']:.0f} d  "
              f"test FAR {s['test_far']['median']:.0%}")
    for n, d in dsum.items():
        print(f"  {n} minus snapshot (early): {d['median']:+.1%} [{d['lo']:+.1%}, {d['hi']:+.1%}], "
              f"better in {d['frac_splits_better']:.0%} of splits, worse in {d['frac_splits_worse']:.0%}")
    print(f"  paper's native 'any detection' rule, full cohort: FAR {native['far']:.0%}, "
          f"sens {native['any_sens']:.0%}, early sens {native['early_sens']:.0%}")

    json.dump(dict(source="TRACERx Black et al. Cell 2025, Zenodo 10.5281/zenodo.14829518 (CC-BY 4.0)",
                   n_patients=len(pts), n_relapsed=len(rel), excluded=excl,
                   target_far=TARGET_FAR, early_days=EARLY_DAYS, n_splits=N_SPLITS,
                   summary=summary, diff_vs_snapshot=dsum, native_rule=native),
              open(OUT, "w"), indent=2)
    print(f"\nsaved -> {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
