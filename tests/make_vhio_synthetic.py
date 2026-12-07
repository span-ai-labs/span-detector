"""Write a SYNTHETIC workbook with the VHIO SampleData columns the analysis reads.

Every value is simulated. It exists only to test scripts/vhio_nadir.py end to end
without touching the real data's outcomes. Progressors get a ctDNA rise from their own
nadir before progression, so a working nadir detector should beat the latest value here.
"""
import sys
import numpy as np
import openpyxl

COLS = ["patient_id", "baseline", "days_from_baseline", "PPM", "LOD (PPM)", "detected",
        "pfs_days", "pfs_event", "tumor_group", "analysis_cohort", "pseudoPD"]


def main(path, n=200, seed=1):  # 200 patients, as in VHIO
    rng = np.random.default_rng(seed)
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "SampleData"
    ws.append(COLS)
    groups = ["CRC", "Melanoma", "NSCLC", "GU", "Other"]
    for p in range(n):
        prog = rng.random() < 0.85
        pfs = float(rng.integers(90, 700))
        base = 10 ** rng.normal(1.5, 0.8)
        nadir_day = rng.uniform(40, max(41, pfs * 0.6))
        rise_start = pfs - rng.uniform(60, 160)
        for line in (1, 2) if rng.random() < 0.1 else (1,):
            days = [-7] + list(np.arange(21, pfs + 60, 42 * rng.integers(1, 3)))[:int(rng.integers(3, 9))]  # median ~5 draws, like VHIO
            for d in days:
                drop = np.exp(-max(0, min(d, nadir_day)) / 30)
                f = base * max(drop, 0.02)
                if prog and d > rise_start:
                    f *= np.exp((d - rise_start) / 25)
                lod = float(np.round(rng.uniform(1.0, 4.0), 2))
                obs = f * 10 ** rng.normal(0, 0.15)
                det = obs > lod * rng.uniform(0.3, 1.0)
                ws.append([f"S{p:03d}", line, float(d), float(obs) if det else 0.0, lod, bool(det),
                           pfs, bool(prog), groups[p % 5], "Primary" if p % 4 else "Validation",
                           "Yes" if p % 37 == 0 else "No"])
    wb.save(path)


if __name__ == "__main__":
    main(sys.argv[1])
