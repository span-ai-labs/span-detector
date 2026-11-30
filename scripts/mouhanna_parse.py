"""
mouhanna_parse.py
=================
Parse Supplementary Table 3 of Mouhanna et al., Int J Cancer 2025 (PDM-MBC,
doi 10.1002/ijc.35292, CC BY 4.0) into one row per draw:
patient, column label, day from C1d1, plasma mL, total ctDNA molecules/mL, imaging.

Needs poppler's `pdftotext -layout`. Tokens are assigned to the nearest column
header by character position. The output is checked by eye against the PDF text
(see results/mouhanna_draws.csv and the write-up for exclusions).

Run:  /usr/local/bin/python3 scripts/mouhanna_parse.py
"""
from __future__ import annotations
import csv, os, re, subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDF = os.path.join(ROOT, "data", "mouhanna2025", "IJC-156-1509-s002.pdf")
OUT = os.path.join(ROOT, "results", "mouhanna_draws.csv")
ROWS = {"Days from C1d1": "day", "Plasma, mL": "plasma_ml",
        "Total ctDNA, molecules/mL plasma": "total_ctdna", "Imaging result": "imaging"}


def tokens(line, start):
    return [(m.start() + (m.end() - m.start()) / 2, m.group())
            for m in re.finditer(r"\S+", line) if m.start() >= start]


def main():
    txt = subprocess.run(["pdftotext", "-layout", PDF, "-"], capture_output=True,
                         text=True, check=True).stdout.splitlines()
    i0 = next(i for i, l in enumerate(txt) if "presented along with imaging results" in l)
    i1 = next(i for i, l in enumerate(txt) if i > i0 and "Supplementary Table 4A. Original" in l and "ctDNA rise." in l)
    lines = txt[i0:i1]
    blocks, cur = [], None
    for k, l in enumerate(lines):
        if "Pre-T" in l:
            hdr = [(c, lab) for c, lab in tokens(l.replace("Scan ", "Scan_"), 0)]
            pid = next(re.match(r"\s*(\d{3})\s*$", x).group(1) for x in lines[k + 1:k + 3]
                       if re.match(r"\s*(\d{3})\s*$", x))
            cur = dict(pid=pid, hdr=hdr, rows={}); blocks.append(cur); continue
        if cur is None:
            continue
        for key, name in ROWS.items():
            pos = l.find(key)
            if pos >= 0 and name not in cur["rows"]:
                cur["rows"][name] = tokens(l, pos + len(key))
        pos = l.find("ctDNA, molecules/mL plasma")
        if pos >= 0 and "Total" not in l:
            cur["n_mut"] = cur.get("n_mut", 0) + 1
            cur.setdefault("mut1", tokens(l, pos + len("ctDNA, molecules/mL plasma")))
    out = []
    for b in blocks:
        # single-mutation blocks print no "Total ctDNA" row: the one mutation is the total
        if "total_ctdna" not in b["rows"] and b.get("n_mut") == 1:
            b["rows"]["total_ctdna"] = b["mut1"]
        b["n_mut"] = b.get("n_mut", 0)
        cols = {lab: dict(patient=b["pid"], col=lab.replace("_", " "), n_mut=b["n_mut"])
                for _, lab in b["hdr"]}
        for name, toks in b["rows"].items():
            for x, v in toks:
                lab = min(b["hdr"], key=lambda h: abs(h[0] - x))[1]
                cols[lab].setdefault(name, v)   # first token wins (footnote text follows)
        out.extend(c for c in cols.values() if c["col"] != ".")   # 123: stray footnote column
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["patient", "n_mut", "col", "day", "plasma_ml", "total_ctdna", "imaging"])
        w.writeheader(); w.writerows(out)
    print(f"{len(blocks)} patient blocks, {len(out)} columns -> {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
