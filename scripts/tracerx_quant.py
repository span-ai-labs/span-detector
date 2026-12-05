"""
tracerx_quant.py
================
Implements prereg/2026-12-tracerx-quantitative.md (committed before this file was
run). Part A: a quantitative censored-Poisson GLR detector (CP-Q) that uses the
reported ppm and the per-draw LoD, against the per-draw call, at a matched 10%
false-alarm rate. Part B: the faint-draw finding with confidence intervals.

Data: TRACERx MRDv6.tsv (Black et al., Cell 2025; Zenodo 10.5281/zenodo.14829518;
CC-BY 4.0). Cohort and harness are imported unchanged from tracerx_realdata.py.

Run:  /usr/local/bin/python3 scripts/tracerx_quant.py        (needs numpy, scipy)
"""
from __future__ import annotations
import json, os, sys, time
from collections import defaultdict
import numpy as np
from scipy.stats import poisson, fisher_exact

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import tracerx_realdata as TR  # noqa: E402  (cohort + harness, unchanged)

# --quick (or SPAN_QUICK=1): fewer resamples for a first look. Point estimates are
# identical; intervals are noisier. Writes a separate file so the canonical
# pre-registered result is never overwritten by a quick run.
QUICK = "--quick" in sys.argv or os.environ.get("SPAN_QUICK") == "1"
OUT = os.path.join(ROOT, "results",
                   "tracerx_quant_quick.json" if QUICK else "tracerx_quant.json")
M_DEFAULT = 7
R_GRID = np.array([0.0, np.log(2) / 120, np.log(2) / 60, np.log(2) / 30])  # per day
A_GRID = np.logspace(-2, 5, 121)                                          # ppm
N_SPLITS, SPLIT_SEED = 200, 2026
N_BOOT, BOOT_SEED = 1000, 2027
N_BOOT_B, BOOT_B_SEED = 2000, 2028
if QUICK:
    N_SPLITS, N_BOOT, N_BOOT_B = 20, 100, 200


# ---------------------------------------------------------------- likelihood
def draw_ll(f, p, M, mode):
    """Per-draw log-likelihood (constants in x dropped) for tumour fraction f (ppm).
    f broadcasts against the draw axis (last axis). mode 'cens' (D1) or 'full' (D2)."""
    N = M / p["lod"]
    lam = np.maximum(N * f, 1e-12)
    det = p["det"] > 0
    if mode == "cens":
        x = N * p["ppm"]                      # p["ppm"] is 0 for non-detects
        ll_det = x * np.log(lam) - lam
        ll_nd = poisson.logcdf(M, lam)
        return np.where(det, ll_det, ll_nd)
    x = N * p["ppm_raw"]                      # sub-LoD point estimates as counts
    return x * np.log(lam) - lam


F0_GRID = np.logspace(-4, 2, 601)


def fit_f0(pts, M, mode):
    """Pooled MLE of the background fraction over the given (non-relapser) draws.
    This is the ORIGINAL prereg spec (see Amendment 1)."""
    tot = np.zeros_like(F0_GRID)
    for p in pts:
        tot += draw_ll(F0_GRID[:, None], p, M, mode).sum(axis=1)
    return float(F0_GRID[np.argmax(tot)])


def fit_f0_median(pts, M, mode):
    """Amendment 1: median of per-patient MLEs (floor = grid minimum, 1e-4 ppm)."""
    return float(np.median([fit_f0([p], M, mode) for p in pts]))


def cpq_path(p, f0, M, mode, r_grid):
    """score[j] = max(0, 2 * max_{tau<=t_j, r, A} [ll1 - ll0]) over draws 0..j."""
    t = p["day"]; n = len(t)
    ll0 = draw_ll(np.array(f0), p, M, mode)                   # (n,)
    dt = t[None, :] - t[:, None]                              # [c, i] = t_i - t_c
    on = dt >= 0
    g = np.exp(np.clip(r_grid[None, :, None] * np.maximum(dt, 0)[:, None, :], 0, 50))  # (c,R,i)
    f = f0 + A_GRID[None, None, :, None] * g[:, :, None, :]                         # (c,R,A,i)
    ll1 = draw_ll(f, p, M, mode)
    ll1 = np.where(on[:, None, None, :], ll1, ll0[None, None, None, :])
    d = np.cumsum(ll1 - ll0[None, None, None, :], axis=-1)    # prefix sums over i
    d = np.where(on[:, None, None, :], d, -np.inf)            # tau must be <= t_j
    best = d.max(axis=(0, 1, 2))
    return np.maximum(0.0, 2.0 * best)


# ---------------------------------------------------------------- detectors
def load():
    pts, excl = TR.load()
    raw = TR.csv.DictReader(open(TR.DATA), delimiter="\t")
    by = defaultdict(dict)
    for r in raw:
        by[r["patient_id"]][int(r["day_registration_sample"])] = float(r["ppm"])
    for p in pts:                              # sub-LoD point estimates for D2/D3
        p["ppm_raw"] = np.array([by[p["pid"]][int(d)] for d in p["day"]])
    return pts, excl


def snapshot(p):
    return p["ppm"].copy()


def snap_faint(p):
    return np.where((p["det"] > 0) | (p["faint"] > 0), p["ppm_raw"], 0.0)


class CPQ:
    """Scores depend on f0 (fit on each calibration half); cache by rounded log10 f0."""
    def __init__(self, pts, M=M_DEFAULT, mode="cens", r_grid=R_GRID, f0_method="median"):
        self.pts, self.M, self.mode, self.r = pts, M, mode, r_grid
        self.fit = fit_f0_median if f0_method == "median" else fit_f0
        self.cache = {}

    def f0_for(self, cal):
        f0 = self.fit([p for p in cal if not p["relapse"]], self.M, self.mode)
        return round(float(np.log10(f0)), 2)

    def scores(self, key):
        if key not in self.cache:
            f0 = 10 ** key
            self.cache[key] = {p["pid"]: cpq_path(p, f0, self.M, self.mode, self.r)
                               for p in self.pts}
        return self.cache[key]


def run_split(cal, test, fixed, cpqs, subgroup):
    out = {}
    for name, sc in fixed.items():
        thr = TR.calibrate([sc[p["pid"]].max() for p in cal if not p["relapse"]])
        out[name] = TR.evaluate(test, sc, thr) | {"threshold": thr}
        out[name]["late_early_sens"] = _sub(test, sc, thr, subgroup)
    for name, cq in cpqs.items():
        key = cq.f0_for(cal); sc = cq.scores(key)
        thr = TR.calibrate([sc[p["pid"]].max() for p in cal if not p["relapse"]])
        out[name] = TR.evaluate(test, sc, thr) | {"threshold": thr, "log10_f0": key}
        out[name]["late_early_sens"] = _sub(test, sc, thr, subgroup)
    return out


def _sub(test, sc, thr, subgroup):
    rel = [p for p in test if p["relapse"] and p["pid"] in subgroup]
    if not rel:
        return np.nan
    e = 0
    for p in rel:
        hit = np.where(sc[p["pid"]] >= thr)[0]
        e += bool(len(hit)) and (p["t_ev"] - p["day"][hit[0]]) >= TR.EARLY_DAYS
    return e / len(rel)


def summ(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return dict(median=float(np.median(x)), lo=float(np.percentile(x, 2.5)),
                hi=float(np.percentile(x, 97.5)), n=int(len(x)))


def verdict(lo, hi):
    if lo > 0: return "beats the per-draw call"
    if hi < 0: return "loses to the per-draw call"
    if lo > -0.05: return "non-inferior (no detectable difference)"
    return "no detectable difference"


def part_a(pts):
    fixed_sc = {"snapshot": {p["pid"]: snapshot(p) for p in pts},
                "snapshot+faint": {p["pid"]: snap_faint(p) for p in pts}}
    cpqs = {"CP-Q": CPQ(pts), "CP-Q-full": CPQ(pts, mode="full"),
            "CP-Q orig-f0": CPQ(pts, f0_method="pooled"),
            "CP-Q-full orig-f0": CPQ(pts, mode="full", f0_method="pooled")}
    sens = {"CP-Q M=5": CPQ(pts, M=5), "CP-Q M=9": CPQ(pts, M=9),
            "CP-Q growth-only": CPQ(pts, r_grid=R_GRID[1:])}
    subgroup = {p["pid"] for p in pts if len(p["det"]) >= 2 and p["det"][:2].sum() == 0}
    comps = list(cpqs) + ["snapshot+faint"] + list(sens)
    res = {}
    for label, n_iter, seed, boot in (("splits", N_SPLITS, SPLIT_SEED, False),
                                      ("bootstrap", N_BOOT, BOOT_SEED, True)):
        rng = np.random.default_rng(seed)
        per = defaultdict(lambda: defaultdict(list)); diff = defaultdict(list); dlate = defaultdict(list)
        t0 = time.time()
        for it in range(n_iter):
            sample = [pts[i] for i in rng.integers(0, len(pts), len(pts))] if boot else pts
            idx = rng.permutation(len(sample)); cut = len(sample) // 2
            cal = [sample[i] for i in idx[:cut]]; test = [sample[i] for i in idx[cut:]]
            m = run_split(cal, test, fixed_sc, cpqs | sens, subgroup)
            for name, d in m.items():
                for k, v in d.items():
                    per[name][k].append(v)
            for name in comps:
                diff[name].append(m[name]["early_sens"] - m["snapshot"]["early_sens"])
                dlate[name].append(m[name]["late_early_sens"] - m["snapshot"]["late_early_sens"])
            if it % 100 == 99:
                print(f"  {label} {it + 1}/{n_iter}  {time.time() - t0:.0f}s", flush=True)
        res[label] = dict(
            metrics={n: {k: summ(v) for k, v in d.items()} for n, d in per.items()},
            diff_early_vs_snapshot={n: summ(v) | dict(
                frac_better=float(np.mean(np.asarray(v) > 0)),
                frac_worse=float(np.mean(np.asarray(v) < 0))) for n, v in diff.items()},
            diff_late_emergers_vs_snapshot={n: summ(v) for n, v in dlate.items()})
    b = res["bootstrap"]["diff_early_vs_snapshot"]
    res["verdicts"] = {n: verdict(b[n]["lo"], b[n]["hi"]) for n in comps}
    res["subgroup_late_emergers"] = dict(
        n=len(subgroup), n_relapsed=sum(p["relapse"] for p in pts if p["pid"] in subgroup))
    non = [p for p in pts if not p["relapse"]]
    res["f0_full_nonrelapsers_ppm"] = {
        "cens_median_amended": fit_f0_median(non, M_DEFAULT, "cens"),
        "full_median_amended": fit_f0_median(non, M_DEFAULT, "full"),
        "cens_pooled_original": fit_f0(non, M_DEFAULT, "cens"),
        "full_pooled_original": fit_f0(non, M_DEFAULT, "full")}
    return res


# ---------------------------------------------------------------- part B
def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    ph = k / n; den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den; h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return (float(c - h), float(c + h))


def part_b(pts):
    units = []                                   # (pid, faint, next_detected)
    for p in pts:
        det = p["det"] > 0
        for j in range(len(det) - 1):
            if det[:j + 1].any():                # stop at the first detection
                break
            units.append((p["pid"], bool(p["faint"][j]), bool(det[j + 1])))
    def tab(u):
        f = [x for x in u if x[1]]; c = [x for x in u if not x[1]]
        return (sum(x[2] for x in f), len(f), sum(x[2] for x in c), len(c))
    kf, nf, kc, nc = tab(units)
    by = defaultdict(list)
    for u in units: by[u[0]].append(u)
    pids = list(by)
    rng = np.random.default_rng(BOOT_B_SEED); rd, rr = [], []
    for _ in range(N_BOOT_B):
        s = [u for i in rng.integers(0, len(pids), len(pids)) for u in by[pids[i]]]
        a, b, c, d = tab(s)
        if b and d:
            rd.append(a / b - c / d)
            if c: rr.append((a / b) / (c / d))
    odds, pf = fisher_exact([[kf, nf - kf], [kc, nc - kc]])
    # patient level
    pt_faint = []
    for p in pts:
        det = p["det"] > 0
        first_det = np.argmax(det) if det.any() else len(det)
        fj = [j for j in range(first_det) if p["faint"][j]]
        if fj:
            j0 = fj[0]
            pt_faint.append(dict(pid=p["pid"], relapse=p["relapse"],
                                 to_detect=float(p["day"][first_det] - p["day"][j0]) if det.any() else None,
                                 to_relapse=float(p["t_ev"] - p["day"][j0]) if p["relapse"] else None))
    nrel = sum(x["relapse"] for x in pt_faint)
    td = [x["to_detect"] for x in pt_faint if x["to_detect"] is not None]
    trl = [x["to_relapse"] for x in pt_faint if x["to_relapse"] is not None]
    base_rel = float(np.mean([p["relapse"] for p in pts]))
    q = lambda v: dict(median=float(np.median(v)), q1=float(np.percentile(v, 25)),
                       q3=float(np.percentile(v, 75)), n=len(v)) if v else None
    return dict(
        n_units=len(units), n_patients=len(pids),
        faint=dict(k=kf, n=nf, p=kf / nf if nf else None, wilson95=wilson(kf, nf)),
        clean=dict(k=kc, n=nc, p=kc / nc, wilson95=wilson(kc, nc)),
        risk_difference=dict(point=kf / nf - kc / nc, ci95_cluster=[float(np.percentile(rd, 2.5)), float(np.percentile(rd, 97.5))]),
        risk_ratio=dict(point=(kf / nf) / (kc / nc), ci95_cluster=[float(np.percentile(rr, 2.5)), float(np.percentile(rr, 97.5))]),
        fisher_p_draw_level=float(pf),
        september_counts=dict(faint="17/50", clean="28/1599"),
        patients_with_faint=dict(n=len(pt_faint), relapsed=nrel, wilson95=wilson(nrel, len(pt_faint)),
                                 cohort_relapse_rate=base_rel,
                                 days_first_faint_to_first_detection=q(td),
                                 days_first_faint_to_relapse=q(trl)))


def main():
    pts, excl = load()
    rel = sum(p["relapse"] for p in pts)
    nd = sum(len(p["day"]) for p in pts)
    print(f"cohort: {len(pts)} patients, {rel} relapsed, {nd} draws; excluded {excl}")
    assert (len(pts), rel, nd) == (350, 131, 2183), "cohort differs from prereg; stop"
    b = part_b(pts)
    print(f"Part B: faint {b['faint']['k']}/{b['faint']['n']}  clean {b['clean']['k']}/{b['clean']['n']}  "
          f"RR {b['risk_ratio']['point']:.1f} {b['risk_ratio']['ci95_cluster']}")
    a = part_a(pts)
    for lab in ("splits", "bootstrap"):
        print(f"\n{lab}: early sensitivity (median [2.5-97.5])")
        for n, s in a[lab]["metrics"].items():
            e = s["early_sens"]; print(f"  {n:18s} {e['median']:.0%} [{e['lo']:.0%}-{e['hi']:.0%}]  "
                                        f"any {s['any_sens']['median']:.0%}  FAR {s['test_far']['median']:.0%}")
        for n, d in a[lab]["diff_early_vs_snapshot"].items():
            print(f"  {n:18s} minus snapshot {d['median']:+.1%} [{d['lo']:+.1%}, {d['hi']:+.1%}]")
    print("\nverdicts (bootstrap CI):", json.dumps(a["verdicts"], indent=1))
    json.dump(dict(prereg="prereg/2026-12-tracerx-quantitative.md",
                   source="TRACERx Black et al. Cell 2025, Zenodo 10.5281/zenodo.14829518 (CC-BY 4.0)",
                   n_patients=len(pts), n_relapsed=rel, n_draws=nd, excluded=excl,
                   M=M_DEFAULT, r_grid_per_day=R_GRID.tolist(), part_a=a, part_b=b),
              open(OUT, "w"), indent=2, default=float)
    print(f"saved -> {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
