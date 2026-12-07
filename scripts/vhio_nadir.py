"""Nadir-relative trajectory vs latest ctDNA value on the VHIO immunotherapy cohort.

Implements prereg/2026-12-vhio-nadir-trajectory.md exactly. Section numbers in the
comments (P1, P2, ...) point at that file. Interpretations of points the
pre-registration leaves open are listed in INTERPRETATIONS below and written into the
output JSON, so the write-up can report them.

Usage:
  python scripts/vhio_nadir.py --methods-checked "<one line: where in the paper's methods
      it says ctDNA results were not returned to clinicians>"
  python scripts/vhio_nadir.py --quick ...       # 20 splits / 100 bootstrap, separate output
  python scripts/vhio_nadir.py --synthetic FILE  # test on a synthetic workbook (no hash check)

The real-data run refuses to start without --methods-checked (P1, last check).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import poisson

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data", "vhio", "SupplementaryTable2(3).xlsx")
SHA256 = "cab6e7351801f90fadd5565734021697a545a432a69609eac476e5eb55a2a492"
PREREG = "prereg/2026-12-vhio-nadir-trajectory.md"

# ---- constants fixed by the pre-registration -------------------------------------
M_DEFAULT = 7                                  # P3: expected molecules at the LoD
R_GRID = np.array([0.0, np.log(2) / 120, np.log(2) / 60, np.log(2) / 30])  # P4, per day
A_GRID = np.logspace(-2, 5, 121)               # P4, ppm
F_NADIR_FLOOR = 0.01                           # P4 step 2, ppm
SIGMA_FLOOR = 0.05                             # P3
SIGMA_MAX_GAP = 42                             # P3, days
SIGMA_BEFORE = 21                              # P3, draws before day 21 only
SCORE_FROM = 21                                # P2, scoring draws from day 21
H_DEFAULT = 84                                 # P2, horizon in days
FAR = 0.10                                     # P5
N_SPLITS, SPLIT_SEED = 200, 2029               # P5
N_BOOT, BOOT_SEED = 1000, 2030                 # P5
NONINF_MARGIN = -0.05                          # P6
POWER_FLOOR = 40                               # P6
EARLY_WARNING_DAYS = 56                        # P7
EMERGING_MIN_PFS, EMERGING_FROM = 180, 84      # P7
GROUP_MIN_UNITS = 20                           # P7

INTERPRETATIONS = [
    "Unit = draws with baseline (treatment line) == 1 for each patient_id; for the "
    "all-lines sensitivity analysis a unit is (patient_id, baseline).",
    "Draws with day >= pfs_days are dropped from a unit (they can be neither scoring "
    "draws nor history for one); their count is reported. The P1 stop check is then "
    "that no kept draw has day >= pfs_days, which holds by construction.",
    "A draw marked detected with PPM <= 0 is treated as a non-detect; the count is "
    "reported.",
    "P4 step 7 is applied literally: for the first draw with day > 0, the nadir is the "
    "baseline draw (P1 definition) when one exists; otherwise step 1 applies.",
    "Sigma (P3) uses pairs of adjacent draws in a unit that are both detected, both "
    "before day 21, and at most 42 days apart. If a split has no such pair, sigma is "
    "the floor (0.05) and this is counted.",
    "f0 for D2 (P4) is the per-unit MLE of a constant tumour fraction over the unit's "
    "kept draws, searched on log10 f in [-4, 6]; 'negative-only units' are units whose "
    "scoring draws are all negative.",
    "The P5 bootstrap draws patients with replacement and treats a patient drawn twice "
    "as two units; the 50/50 split is by resampled unit.",
    "Weighted AUC (P7) is the weighted Mann-Whitney statistic over test-half scoring "
    "draws with the P5 weights (ties count one half).",
    "Patient-level early warning (P7) counts a progressing test unit as warned if any "
    "scoring draw at least 56 days before pfs_days alarms.",
    "Sensitivity analyses (P8) are reported over the 200 splits (median and 2.5-97.5 "
    "percentiles), plus the single authors' split; only the primary analysis gets the "
    "1,000-resample bootstrap.",
]


# ---- loading (P1) ------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def truthy(x):
    if isinstance(x, bool):
        return x
    if x is None:
        return False
    if isinstance(x, (int, float)):
        return x == 1
    return str(x).strip().lower() in ("true", "yes", "1", "y", "detected")


def read_sample_rows(path):
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb["SampleData"]
    it = ws.iter_rows(values_only=True)
    header = [str(c).strip() if c is not None else "" for c in next(it)]
    return [dict(zip(header, r)) for r in it if any(v is not None for v in r)]


def build_units(rows, all_lines=False):
    """Group draws into units and apply the P1 cohort rules and stop checks."""
    by = defaultdict(list)
    for r in rows:
        line = r.get("baseline")
        if line is None or r.get("days_from_baseline") is None:
            continue
        line = int(line)
        if not all_lines and line != 1:
            continue
        key = (str(r["patient_id"]), line) if all_lines else str(r["patient_id"])
        by[key].append(r)

    units, notes = [], defaultdict(int)
    for key, rs in by.items():
        pfs = {float(r["pfs_days"]) for r in rs if r.get("pfs_days") is not None}
        ev = {truthy(r.get("pfs_event")) for r in rs}
        if len(pfs) != 1 or len(ev) != 1:
            raise SystemExit(f"STOP (P1): pfs_days or pfs_event differs within unit {key}")
        pfs_days, pfs_event = pfs.pop(), ev.pop()
        draws = []
        for r in rs:
            d = float(r["days_from_baseline"])
            if d >= pfs_days:
                notes["draws at or after pfs_days, dropped"] += 1
                continue
            ppm = float(r["PPM"] or 0.0)
            lod = float(r["LOD (PPM)"])
            det = truthy(r.get("detected"))
            if det and ppm <= 0:
                notes["detected with PPM <= 0, treated as non-detect"] += 1
                det = False
            draws.append((d, ppm, lod, det))
        if not draws:
            notes["units with no kept draw"] += 1
            continue
        draws.sort()
        day = np.array([x[0] for x in draws])
        if np.any(day >= pfs_days):  # P1 stop check
            raise SystemExit(f"STOP (P1): kept draw at or after pfs_days in unit {key}")
        units.append(dict(
            uid=str(key), pid=str(key[0] if all_lines else key),
            pfs=pfs_days, event=pfs_event,
            day=day, ppm=np.array([x[1] for x in draws]),
            lod=np.array([x[2] for x in draws]), det=np.array([x[3] for x in draws]),
            group=str(rs[0].get("tumor_group")), cohort=str(rs[0].get("analysis_cohort")),
            pseudo=truthy(rs[0].get("pseudoPD")),
        ))
    return units, dict(notes)


# ---- per-unit derived quantities (P1, P2, P4) ---------------------------------------
def prepare(u, H):
    u["v"] = np.where(u["det"], np.log10(np.maximum(u["ppm"], 1e-12)), np.log10(u["lod"] / 2))
    pre = np.where(u["day"] <= 0)[0]
    if len(pre):
        u["base"] = int(pre[-1])
    else:
        early = np.where(u["day"] <= 7)[0]
        u["base"] = int(early[0]) if len(early) else None
    after = np.where(u["day"] > 0)[0]
    u["first_after"] = int(after[0]) if len(after) else None
    u["H"] = H
    scoring, label = [], []
    for j, t in enumerate(u["day"]):
        if not (SCORE_FROM <= t < u["pfs"]):
            continue
        left = u["pfs"] - t
        if u["event"] and left <= H:
            lab = 1
        elif left > H:
            lab = 0
        else:
            continue  # censored within H: excluded (P2)
        scoring.append(j)
        label.append(lab)
    u["scoring"] = np.array(scoring, int)
    u["label"] = np.array(label, int)
    u["nadir"] = np.array([nadir_index(u, j) for j in u["scoring"]], int)
    return u


def nadir_index(u, j):
    if j == 0:
        return -1
    if u["first_after"] is not None and j == u["first_after"] and u["base"] is not None \
            and u["base"] < j:
        return u["base"]
    prev = u["v"][:j]
    m = prev.min()
    return int(np.where(prev == m)[0][-1])  # ties go to the latest (P4 step 1)


# ---- observation model (P3) ---------------------------------------------------------
def draw_ll(f, u, idx, sigma, M):
    """Log-likelihood of draws idx of unit u under tumour fraction f (broadcast on the
    last axis, which runs over idx)."""
    N = M / u["lod"][idx]
    lam = np.maximum(N * f, 1e-300)
    det = u["det"][idx]
    y = np.log10(np.maximum(u["ppm"][idx], 1e-12))
    var = sigma ** 2 + 1.0 / (lam * np.log(10) ** 2)
    ll_det = -0.5 * (y - np.log10(np.maximum(f, 1e-300))) ** 2 / var - 0.5 * np.log(var)
    ll_nd = poisson.logcdf(M, lam)
    return np.where(det, ll_det, ll_nd)


def glr(u, j, start, base_f, sigma, M):
    """GLR for a rise from base_f among draws start..j (P4 steps 3-6)."""
    idx = np.arange(start, j + 1)
    if len(idx) == 0:
        return 0.0
    t = u["day"][idx]
    ll0 = draw_ll(np.full(len(idx), base_f), u, idx, sigma, M).sum()
    taus = t  # tau ranges over the draw days in the window
    dt = t[None, None, None, :] - taus[:, None, None, None]          # tau x 1 x 1 x n
    rise = A_GRID[None, None, :, None] * np.exp(R_GRID[None, :, None, None] * np.maximum(dt, 0))
    f = np.where(dt >= 0, base_f + rise, base_f)                      # tau x r x A x n
    ll1 = draw_ll(f, u, idx, sigma, M).sum(axis=-1).max()
    return max(0.0, 2.0 * (ll1 - ll0))


def unit_mle(u, sigma, M):
    idx = np.arange(len(u["day"]))
    res = minimize_scalar(lambda lf: -draw_ll(np.full(len(idx), 10 ** lf), u, idx, sigma, M).sum(),
                          bounds=(-4, 6), method="bounded")
    return 10 ** res.x


# ---- detectors (P4) -----------------------------------------------------------------
def scores_fixed(u):
    """Detectors that need no calibration: D0, D0b, D3."""
    v, s = u["v"], u["scoring"]
    d0 = v[s]
    d0b = v[s] - v[u["base"]] if u["base"] is not None else np.full(len(s), np.nan)
    d3 = np.array([v[j] - v[k] if k >= 0 else np.nan for j, k in zip(s, u["nadir"])])
    return {"D0": d0, "D0b": d0b, "D3": d3}


def score_d1(u, sigma, M):
    out = []
    for j, k in zip(u["scoring"], u["nadir"]):
        if k < 0:
            out.append(0.0)
            continue
        f_nadir = max(10 ** u["v"][k], F_NADIR_FLOOR)
        out.append(glr(u, j, k + 1, f_nadir, sigma, M))
    return np.array(out)


def score_d2(u, sigma, f0, M):
    return np.array([glr(u, j, 0, f0, sigma, M) for j in u["scoring"]])


# ---- calibration pieces fit on the calibration half only (P3, P4) -------------------
def fit_sigma(cal):
    diffs = []
    for u in cal:
        d, det, v = u["day"], u["det"], u["v"]
        for i in range(len(d) - 1):
            if det[i] and det[i + 1] and d[i + 1] < SIGMA_BEFORE and d[i] < SIGMA_BEFORE \
                    and d[i + 1] - d[i] <= SIGMA_MAX_GAP:
                diffs.append(v[i + 1] - v[i])
    if not diffs:
        return SIGMA_FLOOR, False
    diffs = np.array(diffs)
    mad = np.median(np.abs(diffs - np.median(diffs)))
    return max(1.4826 * mad, SIGMA_FLOOR), True


def fit_f0(cal, sigma, M):
    neg_only = [u for u in cal if len(u["label"]) and not u["label"].any()]
    if not neg_only:
        return 10 ** -4
    return float(np.median([unit_mle(u, sigma, M) for u in neg_only]))


# ---- harness (P5) -------------------------------------------------------------------
def pooled(units, scores, name):
    s, y, w = [], [], []
    for u, sc in zip(units, scores):
        x = sc[name]
        for lab in (0, 1):
            m = (u["label"] == lab) & ~np.isnan(x)
            n = m.sum()
            if n:
                s.append(x[m]); y.append(np.full(n, lab)); w.append(np.full(n, 1.0 / n))
    if not s:
        return np.array([]), np.array([]), np.array([])
    return np.concatenate(s), np.concatenate(y), np.concatenate(w)


def threshold(s, y, w):
    neg = y == 0
    sn, wn = s[neg], w[neg]
    if len(sn) == 0:
        return np.inf
    total = wn.sum()
    # candidates: each negative score and the value just above it, so the threshold can
    # sit between two scores (smallest threshold meeting the false-alarm rule)
    for c in np.concatenate([np.unique(np.concatenate([sn, np.nextafter(sn, np.inf)])), [np.inf]]):
        if wn[sn >= c].sum() / total <= FAR:
            return float(c)
    return np.inf


def sens(s, y, w, thr):
    pos = y == 1
    return float((w[pos] * (s[pos] >= thr)).sum() / w[pos].sum()) if pos.any() else np.nan


def far(s, y, w, thr):
    neg = y == 0
    return float((w[neg] * (s[neg] >= thr)).sum() / w[neg].sum()) if neg.any() else np.nan


def wauc(s, y, w):
    pos, neg = y == 1, y == 0
    if not pos.any() or not neg.any():
        return np.nan
    sp, wp, sn, wn = s[pos], w[pos], s[neg], w[neg]
    gt = (sp[:, None] > sn[None, :]) + 0.5 * (sp[:, None] == sn[None, :])
    return float((wp[:, None] * wn[None, :] * gt).sum() / (wp.sum() * wn.sum()))


DETECTORS = ["D0", "D0b", "D1", "D2", "D3"]
COMPARISONS = [("D1", "D0", "primary"), ("D1", "D3", "secondary"),
               ("D1", "D0b", "secondary"), ("D2", "D0", "secondary")]


def run_split(cal, test, M, sigma_mult=1.0):
    sigma, had = fit_sigma(cal)
    sigma *= sigma_mult
    f0 = fit_f0(cal, sigma, M)
    sc_cal = [dict(scores_fixed(u), D1=score_d1(u, sigma, M), D2=score_d2(u, sigma, f0, M)) for u in cal]
    sc_test = [dict(scores_fixed(u), D1=score_d1(u, sigma, M), D2=score_d2(u, sigma, f0, M)) for u in test]
    out = {"sigma": sigma, "sigma_from_data": had, "f0": f0, "sens": {}, "far": {}, "auc": {}, "warn": {}}
    thr = {}
    for d in DETECTORS:
        thr[d] = threshold(*pooled(cal, sc_cal, d))
        s, y, w = pooled(test, sc_test, d)
        out["sens"][d], out["far"][d], out["auc"][d] = sens(s, y, w, thr[d]), far(s, y, w, thr[d]), wauc(s, y, w)
        warned, prog = 0, 0
        for u, sc in zip(test, sc_test):
            if not u["event"]:
                continue
            prog += 1
            early = (u["pfs"] - u["day"][u["scoring"]]) >= EARLY_WARNING_DAYS
            x = sc[d]
            warned += bool(np.any(early & ~np.isnan(x) & (np.nan_to_num(x, nan=-np.inf) >= thr[d])))
        out["warn"][d] = warned / prog if prog else np.nan
    # P7 emerging-resistance subgroup: same thresholds, units with pfs >= 180, draws from day 84
    sub_units, sub_scores = [], []
    for u, sc in zip(test, sc_test):
        if u["pfs"] < EMERGING_MIN_PFS:
            continue
        keep = u["day"][u["scoring"]] >= EMERGING_FROM
        if keep.any():
            sub_units.append(dict(u, label=u["label"][keep]))
            sub_scores.append({d: sc[d][keep] for d in DETECTORS})
    out["emerging"] = {d: sens(*pooled(sub_units, sub_scores, d), thr[d]) for d in DETECTORS}
    out["emerging_units"] = len(sub_units)
    out["by_group"] = {}
    groups = defaultdict(list)
    for u, sc in zip(test, sc_test):
        groups[u["group"]].append((u, sc))
    for g, pairs in groups.items():
        us, ss = zip(*pairs)
        out["by_group"][g] = {d: sens(*pooled(list(us), list(ss), d), thr[d]) for d in DETECTORS}
    out["thresholds"] = thr
    return out


def summarise(vals):
    x = np.array([v for v in vals if v is not None and not np.isnan(v)])
    if not len(x):
        return None
    return dict(median=float(np.median(x)), lo=float(np.percentile(x, 2.5)),
                hi=float(np.percentile(x, 97.5)), n=int(len(x)))


def verdict(ci, n_pos_units):
    if n_pos_units < POWER_FLOOR:
        return "descriptive only (power floor not met)"
    if ci["lo"] > 0:
        return "beats"
    if ci["lo"] > NONINF_MARGIN:
        return "non-inferior"
    if ci["hi"] < 0:
        return "loses"
    return "no detectable difference"


def splits_analysis(units, n_splits, seed, M, sigma_mult=1.0, label=""):
    rng = np.random.default_rng(seed)
    res = []
    for i in range(n_splits):
        perm = rng.permutation(len(units))
        half = len(units) // 2
        res.append(run_split([units[k] for k in perm[:half]], [units[k] for k in perm[half:]], M, sigma_mult))
        if label and (i + 1) % 20 == 0:
            print(f"  {label}: {i + 1}/{n_splits} splits", flush=True)
    return res


def collect(res):
    out = {"sens": {}, "far": {}, "auc": {}, "warn": {}, "emerging": {}, "diff": {}, "auc_diff": {}}
    for d in DETECTORS:
        for k in ("sens", "far", "auc", "warn", "emerging"):
            out[k][d] = summarise([r[k][d] for r in res])
    for a, b, _ in COMPARISONS:
        out["diff"][f"{a}-{b}"] = summarise([r["sens"][a] - r["sens"][b] for r in res])
        out["auc_diff"][f"{a}-{b}"] = summarise([r["auc"][a] - r["auc"][b] for r in res])
    out["sigma"] = summarise([r["sigma"] for r in res])
    out["sigma_floor_splits"] = int(sum(not r["sigma_from_data"] for r in res))
    out["f0"] = summarise([r["f0"] for r in res])
    return out


def bootstrap(units, n_boot, seed, M):
    rng = np.random.default_rng(seed)
    pids = sorted({u["pid"] for u in units})
    by_pid = defaultdict(list)
    for u in units:
        by_pid[u["pid"]].append(u)
    res = []
    for i in range(n_boot):
        draw = rng.choice(len(pids), size=len(pids), replace=True)
        boot = []
        for c, k in enumerate(draw):
            for u in by_pid[pids[k]]:
                boot.append(dict(u, uid=f"{u['uid']}#{c}"))
        perm = rng.permutation(len(boot))
        half = len(boot) // 2
        res.append(run_split([boot[k] for k in perm[:half]], [boot[k] for k in perm[half:]], M))
        if (i + 1) % 50 == 0:
            print(f"  bootstrap: {i + 1}/{n_boot}", flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--methods-checked", default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--synthetic", default=None)
    ap.add_argument("--skip-sensitivity", action="store_true")
    args = ap.parse_args()

    n_splits, n_boot = (20, 100) if args.quick else (N_SPLITS, N_BOOT)
    if args.synthetic:
        path, tag = args.synthetic, "synthetic"
    else:
        if not args.methods_checked:
            raise SystemExit("STOP (P1): confirm from the paper's methods that ctDNA results "
                             "were not returned to clinicians, then pass --methods-checked "
                             "\"<where it says so>\".")
        path, tag = DATA, "quick" if args.quick else "full"
        if sha256(path) != SHA256:
            raise SystemExit("STOP (P1): data file hash differs from the pre-registration.")
    out_path = os.path.join(ROOT, "results", {"full": "vhio_nadir.json", "quick": "vhio_nadir_quick.json",
                                              "synthetic": "vhio_nadir_synthetic.json"}[tag])

    t0 = time.time()
    rows = read_sample_rows(path)
    units, notes = build_units(rows)
    units = [prepare(u, H_DEFAULT) for u in units]
    n_pos_units = sum(int(u["label"].any()) for u in units)
    print(f"units {len(units)}, scoring draws {sum(len(u['scoring']) for u in units)}, "
          f"units with a positive scoring draw {n_pos_units}; notes {notes}", flush=True)

    result = dict(prereg=PREREG, source="Zenodo 17496736 (Garralda et al., Clin Cancer Res 2025), CC BY 4.0",
                  data_sha256=None if args.synthetic else SHA256, mode=tag,
                  methods_checked=args.methods_checked, interpretations=INTERPRETATIONS,
                  cohort=dict(units=len(units), scoring_draws=int(sum(len(u["scoring"]) for u in units)),
                              positive_draws=int(sum(u["label"].sum() for u in units)),
                              units_with_positive=n_pos_units, notes=notes),
                  n_splits=n_splits, n_boot=n_boot)

    print("primary: splits", flush=True)
    main_splits = splits_analysis(units, n_splits, SPLIT_SEED, M_DEFAULT, label="primary")
    result["splits"] = collect(main_splits)
    groups = defaultdict(int)
    for u in units:
        groups[u["group"]] += 1
    result["splits"]["by_group"] = {
        g: {d: summarise([r["by_group"].get(g, {}).get(d, np.nan) for r in main_splits]) for d in DETECTORS}
        for g, n in groups.items() if n >= GROUP_MIN_UNITS}
    print("primary: bootstrap", flush=True)
    boot = bootstrap(units, n_boot, BOOT_SEED, M_DEFAULT)
    result["bootstrap"] = collect(boot)
    result["verdicts"] = {f"{a}-{b}": dict(kind=kind, ci=result["bootstrap"]["diff"][f"{a}-{b}"],
                                           verdict=verdict(result["bootstrap"]["diff"][f"{a}-{b}"], n_pos_units))
                          for a, b, kind in COMPARISONS}
    fars = {d: result["splits"]["far"][d]["median"] for d in DETECTORS if result["splits"]["far"][d]}
    result["far_flag"] = (max(fars.values()) - min(fars.values())) > 0.03 if fars else None

    if not args.skip_sensitivity:
        sens_out = {}
        for name, kw in [("H=56", dict(H=56)), ("H=112", dict(H=112)), ("sigma x0.5", dict(sm=0.5)),
                         ("sigma x2", dict(sm=2.0)), ("M=5", dict(M=5)), ("M=9", dict(M=9)),
                         ("all lines", dict(all_lines=True)), ("pseudoPD excluded", dict(no_pseudo=True))]:
            us, _ = build_units(rows, all_lines=kw.get("all_lines", False))
            if kw.get("no_pseudo"):
                us = [u for u in us if not u["pseudo"]]
            us = [prepare(u, kw.get("H", H_DEFAULT)) for u in us]
            print(f"sensitivity: {name}", flush=True)
            r = splits_analysis(us, n_splits, SPLIT_SEED, kw.get("M", M_DEFAULT), kw.get("sm", 1.0))
            sens_out[name] = collect(r)["diff"]
        cal = [u for u in units if u["cohort"].lower().startswith("primary")]
        val = [u for u in units if u["cohort"].lower().startswith("validation")]
        if cal and val:
            r = run_split(cal, val, M_DEFAULT)
            sens_out["authors' split"] = {f"{a}-{b}": r["sens"][a] - r["sens"][b] for a, b, _ in COMPARISONS}
            sens_out["authors' split"]["n_cal"], sens_out["authors' split"]["n_val"] = len(cal), len(val)
        result["sensitivity"] = sens_out

    result["runtime_s"] = round(time.time() - t0, 1)
    with open(out_path, "w") as fh:
        json.dump(result, fh, indent=1, default=float)
    print(f"\nprimary D1 - D0 (bootstrap): {result['verdicts']['D1-D0']}")
    print(f"saved -> {os.path.relpath(out_path, ROOT)}")


if __name__ == "__main__":
    main()
