"""Independent generator, geometric and optical controls on one registration."""

from fractions import Fraction as F
from itertools import combinations, pairwise, permutations
from math import log, pi, sqrt

import numpy as np
import pytest

from . import range_shape as shape
from .test_motion import same, saved
from .test_return_words import history, instrument

N = shape.SITES


def complete(machine, word, horizon, every):
    """Use the absolute squares from the v4 generators, including spectators.

    Each local test destroys the mark coherence. Propagate probabilities
    for every prefix, restoring all reports except the requested one.
    """
    matrices, at, _ = machine
    steps = [abs(u) ** 2 for u in matrices]
    participating = [set(np.flatnonzero(p.diagonal() < 0.75)) for p in steps]
    end = {
        i: max(t for t, sites in enumerate(participating) if i in sites)
        for i in at.values()
    }
    src = at[word[0]]
    pending = np.zeros((len(word) - 1, 7))
    pending[0, src] = 1
    result = np.zeros(horizon + 2)
    for j in range(1, len(steps) * horizon + 1):
        n, slot = divmod(j + end[src], len(steps))
        pending = pending @ steps[slot].T
        for k in reversed(range(len(pending))):
            i = at[word[k + 1]]
            if slot != end[i] and not (every and i != src and i in participating[slot]):
                continue
            if k + 1 == len(pending):
                result[n] += pending[k, i]
            else:
                pending[k + 1, i] += pending[k, i]
            pending[k, i] = 0
    result[-1] = pending.sum()
    return result


def test_followup_distributions():
    base = saved("return_words")
    data = saved("range_order")
    machine = instrument(data, 3)
    assert data["mark"] == 3 and data["background"] == 1
    assert data["attempts_per_word"] == 2**22
    assert data["bins"] == [*range(7), "unfinished"]
    for rule, panels in data["trials"].items():
        assert len(panels) == 47
        for word, panel in panels.items():
            p = complete(machine, word, 6, rule == "every_remote")
            expected = np.array([float(F(a)) for a in panel["probabilities"]])
            assert np.allclose(p, expected, atol=3e-13, rtol=0)
            assert expected[np.flatnonzero(expected)[0]] >= 1 / 1024
            if len(word) == 3:
                # Move the detector to the first local encounter and leave
                # the unobserved amplitudes coherent between exposures.
                t = base["seven_clocks"][word[:2]][0]
                before = history(machine, word, 6, expanded=True)
                assert (
                    np.flatnonzero(before > 1e-15)[0] == np.flatnonzero(p > 0)[0] == t
                )
    r = saved("range_shape")["timing"]
    assert r["last"]["other"] == {
        "BCDB": 4,
        "BDCB": 3,
        "ABABA": 4,
        "BCBCB": 4,
        "BABAB": 4,
    }
    assert r["every_remote"]["other"] == {
        "BCDB": 3,
        "BDCB": 3,
        "ABABA": 4,
        "BCBCB": 4,
        "BABAB": 4,
    }
    assert all(v["first"]["BD"] == 3 and v["first"]["AD"] == 4 for v in r.values())


def test_end_axes_without_any_clock_rates():
    rec = shape.run()
    same(rec, saved("range_shape"))
    assert set(rec["transfers"].values()) == {"1/14"} and len(rec["transfers"]) == 12
    assert rec["only_C"]["CB"] == "1/2" and rec["only_C"]["CD"] == "1/4"
    raw = saved("return_words")["seven_clocks"]
    assert rec["minimal"] == ["AC", "AD", "BE", "BG", "CE", "CF", "CG", "DF"]
    # Even a distinct nonlinear rescaling at each origin preserves the fit.
    times = {
        i + j: 2 ** (n + N.index(i)) - 13 * N.index(i) for (i, j), (n, _) in raw.items()
    }
    # Construct the unique 3D realization from the two outside equilateral
    # triangles and the axis determined by B, C, D.
    x = np.zeros((7, 3))
    x[:, 0] = [-1.5, -1, 0, 1, 1.5, -1.5, 1.5]
    x[[0, 5], 1] = [sqrt(0.75), -sqrt(0.75)]
    x[[4, 6], 2] = [sqrt(0.75), -sqrt(0.75)]
    d2 = ((x[:, None] - x[None]) ** 2).sum(axis=-1)
    assert np.allclose(d2, rec["squared_ranges"])
    assert np.allclose(x[[0, 5, 2]].mean(axis=0), x[1])
    assert np.allclose(x[[4, 6, 2]].mean(axis=0), x[3])
    assert np.allclose(x[[1, 3]].mean(axis=0), x[2])
    for team, data in rec["teams"].items():
        used, coef = shape.solve(shape.select(times, team))
        assert used == data["ties"] and coef == [1, F(3, 4), F(3, 4), 0, 0, 0]
        y = np.array(data["positions"])
        assert np.allclose(((y[:, None] - y[None]) ** 2).sum(axis=-1), d2)
        assert data["check"] == {"comparisons": 105, "ties": 23, "mismatch": []}
    for a, b in permutations(N, 2):
        for c in N.replace(a, "").replace(b, ""):
            assert np.sign(times[a + b] - times[a + c]) == np.sign(
                round(d2[N.index(a), N.index(b)] - d2[N.index(a), N.index(c)], 10)
            )
    assert rec["motion"]["located"] == 101 and rec["motion"]["ambiguous"] == 7
    trail = rec["motion"]["example"]
    assert trail["word"] == "ABCDE" and trail["chance_given_A"] == "1/16"
    assert np.allclose(trail["speeds"], 2 * log(3) / pi)
    assert np.linalg.det(np.array(trail["steps"])[[0, 1, 3]]) ** 2 == pytest.approx(
        9 / 16
    )
    assert trail["angle_between_first_two"] == pytest.approx(60.0)


def test_plane_and_higher_dimension_controls():
    rec = saved("range_shape")
    t = rec["timing"]["last"]["first"]
    # Identify the two transverse axes. A single increasing set of bins
    # suffices for all senders, including with equal adjacent distances.
    z = np.array(rec["teams"]["AC"]["positions"])
    assert np.linalg.matrix_rank(z) == 3
    plane = np.array([[-3, 1], [-2, 0], [0, 0], [2, 0], [3, 1], [-3, -1], [3, -1]]) * [
        0.5,
        sqrt(0.75),
    ]
    for i, j in permutations(N, 2):
        r2 = np.linalg.norm(plane[N.index(i)] - plane[N.index(j)]) ** 2
        assert 2 + np.searchsorted([2, 5, 8], r2) == t[i + j]
    checks = rec["alternatives"]
    assert checks["coarse_plane"]["mismatch"] == ["AEG", "EAF", "FEG", "GAF"]
    assert len(checks["signed"]["mismatch"]) == 8
    assert len(checks["port"]["mismatch"]) == 12
    assert checks["port"]["relative_mean_C"] == pytest.approx(
        sqrt((1 - 1 / sqrt(5)) / 2)
    )
    # The untransformed counts also preserve all comparisons, in six dimensions.
    dense = np.array([[t[i + j] if i != j else 0 for j in N] for i in N])
    gram = (dense[0, None, :] ** 2 + dense[:, 0, None] ** 2 - dense**2) / 2
    assert np.linalg.eigvalsh(gram[1:, 1:]).min() > 0.3
    # Omitting the mixed-product tests permits the two transverse
    # displacements to coincide. Dropping just one pivot leaves a free parameter.
    for team in shape.PAIRS:
        ties = rec["teams"][team]["ties"]
        rows = [v for q, v in shape.equations(t) if q in ties]
        for subset in combinations(rows, 4):
            assert np.linalg.matrix_rank(np.array(subset, dtype=float)[:, 1:]) == 4
    changed = t.copy()
    changed["AD"] = changed["AB"]
    with pytest.raises(ValueError, match="Inconsistent"):
        shape.solve(changed)


def test_conformal_echo_order():
    from scipy.integrate import quad

    rec = saved("range_shape")
    light = rec["prompt_paths"]
    the_port = rec["alternatives"]["port"]["prompt_paths"]
    assert all(light[w] == pytest.approx(4) for w in ("BDB", "BCDB", "BDCB", "BCBCB"))
    assert light["ADA"] == pytest.approx(2 * sqrt(7)) and light[
        "ABABA"
    ] == pytest.approx(4)
    b = sqrt(2 + 2 / sqrt(5))
    assert the_port["BDB"] == pytest.approx(2 * b)
    assert the_port["BCDB"] == pytest.approx(2 + b)
    assert the_port["BDB"] < the_port["BCDB"] < the_port["BCBCB"]
    signed = rec["alternatives"]["signed"]["prompt_paths"]
    assert light["BDB"] / light["BABAB"] == pytest.approx(1.0)
    assert the_port["BDB"] / the_port["BABAB"] == pytest.approx(b / 2)
    assert signed["BDB"] / signed["BABAB"] == pytest.approx(2 / sqrt(3))
    # Integrate the null ray for each leg with expansion between turns.
    # The two interpretations share one local C calibration.
    for lengths in (light, the_port, signed):
        for x in (0.02, 0.1, 0.2):
            for word, path in lengths.items():
                if not word.startswith("B"):
                    continue
                t = 0
                for i, j in pairwise(word):
                    leg = {
                        frozenset("BD"): lengths["BDB"] / 2,
                        frozenset("AB"): lengths["ABABA"] / 4,
                    }.get(frozenset((i, j)), 1)
                    arrival = -log(np.exp(-t) - x * leg)
                    assert quad(lambda v: np.exp(-v), t, arrival)[0] == pytest.approx(
                        x * leg
                    )
                    t = arrival
                assert 1 - np.exp(-t) == pytest.approx(path * x)


def test_single_clock_resolution():
    # Start both light rays at A in the same comoving preparation.
    # A de Sitter model supplies the clock map here as an algebraic control.
    # No simulated mark duration enters as an optical time.
    limits = np.linspace(0, 1, 1001)
    low, high = [np.sqrt(10.5 + sign * 1.5 * limits) for sign in (-1, 1)]
    assert high[-1] / low[-1] == pytest.approx(2 / sqrt(3))
    for expansion in (0.01, 0.05, 0.1, 0.13, 0.14, 0.144):
        q = np.log1p(-2 * expansion * high) / np.log1p(-2 * expansion * low)
        assert np.all(q + 1e-13 >= high / low)
        assert np.all(limits <= 7 * (q * q - 1) / (q * q + 1) + 1e-13)
        assert np.all(limits[q < 2 / sqrt(3)] < 1)
    # The box includes the allowed local measurements. At its corners
    # saturate either sign of the bound on the comoving range split.
    from itertools import product

    for r, s, x, y, sign in product(
        (0.70, 0.80), (0.70, 0.80), (-0.05, 0.05), (-0.05, 0.05), (-1, 1)
    ):
        m = 9 + r + s - 6 * x
        z = 3 * y + sign * m / 40
        gram = np.array([[1, x, y], [x, r, z], [y, z, s]])
        assert abs(z) <= 0.4225 + 1e-12
        assert np.linalg.eigvalsh(gram).min() >= 0.2275 - 1e-12
        p = shape.TWICE @ np.linalg.cholesky(gram) / 2
        far = np.sum((p[[4, 6]] - p[0]) ** 2, axis=1)
        assert far.mean() == pytest.approx(m)
        assert (far[0] - far[1]) / 2 == pytest.approx(6 * y - 2 * z)
