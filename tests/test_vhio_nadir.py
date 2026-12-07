"""Unit checks for scripts/vhio_nadir.py on hand-made units (no real data)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import vhio_nadir as V  # noqa: E402


def unit(days, ppm, det, pfs, event, lod=2.0):
    u = dict(uid="u", pid="u", pfs=float(pfs), event=event, day=np.array(days, float),
             ppm=np.array(ppm, float), lod=np.full(len(days), lod), det=np.array(det, bool),
             group="g", cohort="Primary", pseudo=False)
    return V.prepare(u, V.H_DEFAULT)


def test_labels_and_scoring_window():
    u = unit([-5, 10, 21, 60, 200], [50, 20, 10, 8, 30], [1, 1, 1, 1, 1], pfs=250, event=True)
    # day 10 is before 21 so not scored; 21 and 60 are > 84 days before pfs -> negative; 200 -> positive
    assert list(u["day"][u["scoring"]]) == [21, 60, 200]
    assert list(u["label"]) == [0, 0, 1]
    c = unit([-5, 21, 200], [50, 10, 30], [1, 1, 1], pfs=250, event=False)
    assert list(c["day"][c["scoring"]]) == [21]  # censored within 84 days is excluded


def test_nadir_rules():
    u = unit([-5, 21, 42, 63], [50, 5, 9, 4], [1, 1, 1, 1], pfs=400, event=True)
    # first draw after baseline -> nadir is the baseline draw (P4 step 7)
    assert u["nadir"][0] == 0
    # draw at day 63: lowest of draws 0..2 is day 21 (index 1)
    assert u["nadir"][list(u["scoring"]).index(3)] == 1


def test_threshold_matches_far():
    s = np.array([0.0, 1.0, 2.0, 3.0, 5.0, 5.0])
    y = np.array([0, 0, 0, 0, 1, 1])
    w = np.ones(6)
    thr = V.threshold(s, y, w)
    assert 3.0 < thr < 5.0                       # just above the highest negative
    assert V.far(s, y, w, thr) <= V.FAR
    assert V.sens(s, y, w, thr) == 1.0
    # with 20 negatives, the top 2 may alarm (10%)
    s2 = np.arange(20.0); y2 = np.zeros(20, int); w2 = np.ones(20)
    t2 = V.threshold(s2, y2, w2)
    assert 17.0 < t2 <= 18.0 and V.far(s2, y2, w2, t2) == 0.10


def test_glr_rise_scores_higher_than_flat():
    up = unit([-5, 21, 42, 63, 84], [10, 2, 2, 8, 40], [1, 1, 1, 1, 1], pfs=150, event=True)
    flat = unit([-5, 21, 42, 63, 84], [10, 2, 2, 2.1, 1.9], [1, 1, 1, 1, 1], pfs=400, event=False)
    s_up = V.score_d1(up, 0.1, 7)[-1]
    s_flat = V.score_d1(flat, 0.1, 7)[-1]
    assert s_up > s_flat >= 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
