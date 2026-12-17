"""Independent finite checks of unmarked launch and arrival tomography."""

from copy import deepcopy
from itertools import permutations, product
from math import pi, sqrt

import numpy as np
import pytest

from . import local_axes as l

RAW = l.read(l.INPUT)
OUT = l.read(l.HERE / "local_axes.json")
CHECK = l.read(l.HERE / "local_axes.checks.json")


def test_replay_and_consistency():
    assert l.make() == OUT
    assert l.checks() == CHECK
    assert CHECK["sampling_bound"] < 7e-36
    for home, view in CHECK["labs"].items():
        assert view["alternatives"] == {
            "alignments": 256,
            "word_maps": 8,
            "injective_maps": 8,
            "injective_with_TY_unit_word": 1,
            "passing_signs": 1,
        }
        assert len(view["independent_recovery"]["components"]) == 6
        assert view["independent_recovery"]["min_abs_determinant"] > 0.22
        assert view["held"]["reserve"]["joint_bins"] == 234
        assert view["held"]["reserve"]["max_bin_error"] < 3.16e-8
        assert view["held"]["reverse"]["raw_antipodal_max_error"] > 0.55
        assert view["unmarked_surveys"]["max_square_disagreement"] < 3.63e-6
        direct = view["direct_angles"]
        assert direct["panels"] == 16
        assert direct["max_abs_stock_gap"] < 3.11e-7
        assert direct["max_square_radius"] < 2.449e-5
        assert (
            np.linalg.eigvalsh(direct["home_gram"])[0]
            - 2 * direct["off_diagonal_radius"]
            > 0.105
        )
        assert OUT["homes"][home]["remaining_unit"] == ["TY"]


def test_cyclotomic_alphabet():
    from ....reciprocal_seam.coupled import joint_structure as e
    from ... import charts

    bank, opposite = e.turns()
    assert tuple(opposite) == charts._opposites()
    P = [p for p, _ in bank]
    values = set()
    for i, j in product(range(12), repeat=2):
        u = e.trace(P[i] * P[j])
        v = e.trace(P[i] * P[opposite[j]])
        d = u - v
        values.add(d)
        assert (d * d - 1) * (5 * d * d - 1) == e.FIELD.zero
        assert (1 + d) ** 2 == 4 * u and (1 - d) ** 2 == 4 * v
        native = charts.booked_generators()[:, :3, :3]
        signed = np.trace(native[i] @ (native[j] - native[j].conj())).real
        assert abs(l.alphabet(signed) - signed) < 2e-12
    assert len(values) == 4


def test_only_four_signs_and_stocks():
    for home, t in RAW["labs"].items():
        team = deepcopy(t)
        del team["reverse"], team["reserve"]
        for rec in team["contacts"]:
            rec["bins"] = [row[:2] for row in rec["bins"][:2]]
        team["contacts"].reverse()
        result = l.reconstruct(home, team)[0]
        for key in ("words", "frames", "squares", "permutations"):
            assert result[key] == OUT["homes"][home][key]
        a = team["contacts"][0]["bins"][0][0]
        a[1] = a[2]
        a[0] = l.N - sum(a[1:])
        with pytest.raises(ValueError, match="Unresolved local"):
            l.reconstruct(home, team)


def test_quiet_and_wrong_reversal():
    for h, t in RAW["labs"].items():
        team = deepcopy(t)
        panel = team["contacts"][0]["bins"]
        for r in panel:
            for q in r:
                q[1], q[2] = q[2], q[1]
        # The paired post on a leaf may have no other sender for
        # comparison. Test reciprocal polarity at the directly tested arm.
        with pytest.raises(ValueError, match="arm match|prediction"):
            l.check_panels(
                team,
                {x: np.asarray(a) for x, a in OUT["homes"][h]["frames"].items()},
                l.read(l.PULSE)["reserve"]["fields"],
            )
        panel[1][1] = [l.N, 0, 0, 0]
        with pytest.raises(ValueError, match="resolved arrival"):
            l.match(panel)


def test_initial_charge_probability():
    # The initial outward mean is 0 or 1. Reflection about 1/2
    # makes both choices give the same Gaussian-averaged crossing.
    z, w = np.polynomial.hermite.hermgauss(16)
    g = pi / 4
    omega = np.hypot(g, (6 * z - 0.5) / 108)
    exact = w @ ((g * np.sin(omega) / omega) ** 2) / sqrt(pi)
    for t in RAW["labs"].values():
        for row in t["contacts"] + t["reverse"]:
            p = 1 - np.asarray(row["bins"])[:, :, 0] / l.N
            assert np.max(abs(p - exact)) < l.EPS


def test_contrast_transport_and_blind_ranges():
    # Predict all pair powers from the three recovered classes. Check
    # against the unmarked wave records at the other home too.
    for h, u in OUT["homes"].items():
        co = CHECK["labs"][h]["held"]
        G = np.array(u["gram"])
        D = np.array(co["template"])
        assert np.max(abs(D @ np.linalg.solve(G, D.T) - G)) < 2e-5
        assert np.linalg.det(G) > 0.22
        assert len(u["squares"]) == 36
        for (x, y), d in u["squares"].items():
            v = np.array(u["positions"][x]) - u["positions"][y]
            assert abs(v @ v - d) < 1e-12
            w = np.array(u["words"][x]) - u["words"][y]
            exact = np.dot(w, w) * (1 + 1 / sqrt(5)) - w.sum() ** 2 / sqrt(5)
            assert abs(exact - d) <= u["square_errors"][l.key(x, y)]
        assert u["least"] - 3 * u["gram_error"] > 0.105


def test_two_by_two():
    seen = set()
    for p in permutations(l.S):
        code = tuple(p[i] == j for i, j in product(l.T, repeat=2))
        assert code not in seen
        seen.add(code)
    assert len(seen) == 6


def test_directional_reversal_is_measured():
    for h, t in RAW["labs"].items():
        team = deepcopy(t)
        post = team["reverse"][0]
        post["slot"] = (post["slot"] + 1) % 3
        with pytest.raises(ValueError, match="Contradictory measured reversal"):
            l.orbit_reconstruction(h, team)
