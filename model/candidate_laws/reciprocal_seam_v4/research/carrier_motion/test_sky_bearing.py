"""Check all first writes independently of the calibrated frames."""

import json
from fractions import Fraction as F

import numpy as np

from . import sky_bearing as s
from .test_motion import same, saved


def test_all_electric_transfers_and_local_balance():
    trials = saved("sky_bearing_tapes")
    original = saved("sky_signal_arms")
    for k, w in zip((1, 3), trials["windows"], strict=True):
        edges = [(x, y) for x, y, r, h in w["pilots"]]
        C = np.asarray([r for x, y, r, h in w["pilots"]], dtype=object)
        boundary = np.sum(abs(C), axis=1) == 1
        weights = abs(C) * F(1, 4)
        weights[boundary] *= 2
        for mode, old, d in (
            ("pulse", "original", 3),
            ("reversal", "opposite", -3),
            ("blank", "blank", 0),
        ):
            x, y = w["launch"]
            j = edges.index(tuple(sorted((x, y))))
            e = np.zeros(len(edges), dtype=object)
            e[j] = F(d if x < y else -d)
            b = np.full(10, F(0), dtype=object)
            faces, taps = s.readings(w, mode)
            for t in range(4):
                q = b - C.T @ e / 3
                assert (faces[t] == q).all()
                u = e + C @ q / 3
                r = q - C.T @ u / 3
                start = weights.T @ (e * e) + b * q / 2
                end = weights.T @ (u * u) + q * r / 2
                paid = np.full(10, F(0), dtype=object)
                for z in np.flatnonzero(~boundary):
                    i = int(np.flatnonzero(C[z] == 1).item())
                    j = int(np.flatnonzero(C[z] == -1).item())
                    flow = (e[z] + u[z]) * (q[i] + q[j]) / 12
                    paid[i] += flow
                    paid[j] -= flow
                assert (end - start + paid == 0).all() and sum(start) == sum(end) == F(
                    d * d, 2
                )
                for a in (w["root"], w["next"]):
                    old_rows = original["cases"][k][old][str(a)]
                    assert taps[a][t].tolist() == [
                        F(old_rows[y][t]) for y in sorted(old_rows)
                    ]
                b, e = q, u


def test_first_path_counts():
    out = saved("sky_bearing")
    same(json.loads(json.dumps(s.make())), out)
    for w, c in zip(saved("sky_bearing_tapes")["windows"], out["cases"], strict=True):
        # K=6I-A. The first nonzero value counts shortest paths.
        C = np.asarray([r for x, y, r, h in w["pilots"]], int)
        A = 6 * np.eye(10, dtype=int) - C.T @ C
        start = np.array(list(map(int, w["trials"]["pulse"]["turns"][0])))
        for j, t in enumerate(c["arrivals"]):
            assert all(
                (np.linalg.matrix_power(A, i) @ start)[j] == 0 for i in range(t - 1)
            )
            n = (np.linalg.matrix_power(A, t - 1) @ start)[j]
            assert F(-int(n), 3 * 9 ** (t - 1)) == F(c["first_signed"][j])
        assert sum(x == y for x, y in zip(c["arrivals"], c["front"], strict=True)) == 8
        co = [
            abs(F(v))
            for v, q in zip(c["first_signed"], c["arrivals"], strict=True)
            if q == 3
        ]
        assert max(co) == 2 * min(co)
        assert abs(c["apparent_normal"] + 1 / (3 * s.orient.C)) < 1e-12


def test_held_pairs_and_centre():
    for c in saved("sky_bearing")["cases"]:
        sample = c["pair_readings"]
        held = [d for d in sample if not d["used"]]
        assert len(held) == 4 and sum(v["prediction"] == v["joint"] for v in held) == 3
        for d in sample:
            p, y, z = d["p_y_z"]
            assert d["prediction"] * 2 == 5 + p + y + z
            if p >= -1:
                assert d["joint"] + d["first"] == 5 + p + y
        assert [(a["extent"], a["early"], a["joint"]) for a in c["same_centre"]] == [
            (1, 2, 3),
            (3, 2, 4),
        ]
        assert abs(c["slowness"] - np.sqrt(2 / (3 * (1 + s.orient.G)))) < 1e-12


def test_angular_restriction_and_noise_margin():
    # In orthonormal pair coordinates, v and the extent coefficient
    # have equal absolute value when both inputs follow the same front.
    for c in saved("sky_bearing")["cases"]:
        late = []
        early = []
        design = []
        for row in c["pair_readings"]:
            p, y, z = row["p_y_z"]
            if p < -1:
                continue
            design.append([1, np.sqrt(3) * p, y, z])
            late.append(row["joint"])
            early.append(row["first"])
        assert np.linalg.matrix_rank(design) == 4
        for delays, sense in ((late, 1), (early, -1)):
            fit = np.linalg.lstsq(design, delays, rcond=None)[0]
            assert s.orient.peak(design @ fit - delays) < 1e-12
            assert abs(sense * fit[3] - abs(fit[2])) < 1e-12
        assert min(abs(F(x)) for x in c["first_signed"]) == F(1, 243)
    for w in saved("sky_bearing_tapes")["windows"]:
        pulse, _ = s.readings(w, "pulse")
        reverse, _ = s.readings(w, "reversal")
        blank, _ = s.readings(w, "blank")
        for k in range(10):
            a = pulse[:, k]
            for offset in (-F(1, 487), F(1, 487)):
                for b in (a, reverse[:, k]):
                    assert s.first(abs(b + offset) > F(1, 486)) == s.first(a)
                assert s.first(abs(blank[:, k] + offset) > F(1, 486)) is None
