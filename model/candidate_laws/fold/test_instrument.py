"""Check the Fold cell, complete actuator and measured two-column words."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import re

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from scipy.linalg import expm

from . import frames, instrument
from ...executable_model import carrier

ROOT = Path(__file__).resolve().parents[3] / "Lean"


def packet(faces, relabel):
    text = (ROOT / "ObserverPatchHolography/CoreAxioms.lean").read_text()
    body = text.split("def orientedFaces :", 1)[1].split("/--", 1)[0]
    expected = re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", body)
    assert len(expected) == 20
    assert Counter(tuple(map(int, row)) for row in expected) == Counter(faces)
    graph = (ROOT / "Screen/PortFrameGram.lean").read_text()
    cases = graph.split("def neighbors :", 1)[1].split("/--", 1)[0]
    edges = Counter()
    for i, near in re.findall(r"\|\s*(\d+)\s*=>\s*\[([\d, ]+)\]", cases):
        edges.update((int(i), int(j)) for j in near.split(","))
    assert len(edges) == 60 == sum(edges.values())
    assert edges == Counter((a, b) for f in faces for a, b in zip(f, f[1:] + f[:1]))
    assert sorted(relabel) == list(range(12))
    assert all(relabel[frames.opposite[i]] == 11 - relabel[i] for i in range(12))
    assert {tuple(sorted((relabel[a], relabel[b]))) for a, b in carrier.CELL_SEAMS} == {
        (i, j) for i, j in edges if i < j
    }
    for i in range(12):
        ring = frames.R[i]
        assert len(set(ring)) == len(ring) == 5
        assert all((relabel[i], relabel[j]) in edges for j in ring)
        for j, k in zip(ring, ring[1:] + ring[:1]):
            assert (relabel[j], relabel[k]) in edges


def test_boundary_and_wrong_order_controls():
    packet(frames.faces, frames.lean)
    a, b, c = frames.faces[0]
    with pytest.raises(AssertionError):
        packet(((a, c, b), *frames.faces[1:]), frames.lean)
    with pytest.raises(AssertionError):
        packet(frames.faces, (frames.lean[1], frames.lean[0], *frames.lean[2:]))


def test_oriented_pentagons_and_proper_turns():
    # Follow each Lean face into the signed matrix entry used by a pulse.
    faces = {tuple(frames.lean.index(i) for i in face) for face in frames.faces}
    cycles = {t[j:] + t[:j] for t in faces for j in range(3)}
    for i, j, k in cycles:
        assert instrument.A0[i, k, j] == 1
        assert instrument.A0[i, j, k] == -1
    for i, ring in enumerate(frames.R):
        far = tuple(frames.opposite[j] for j in ring)
        for j, k in zip(far, far[2:] + far[:2]):
            assert instrument.A1[i, k, j] == 1
            assert instrument.A1[i, j, k] == -1
    assert len(set(frames.turns)) == 60
    for g in frames.turns:
        assert {tuple(g[i] for i in t) for t in cycles} == cycles
    assert not {tuple(frames.opposite[i] for i in t) for t in cycles} & cycles


def test_all_distinct_gateway_triples():
    for i, j, k in permutations(frames.ports, 3):
        f = frames.frame(i, (j, k))
        assert f in frames.turns and f[i] == 0
        assert f == frames.frame(i, (k, j))


def test_all_commands_all_charts():
    # Every signed single-port calibration command before rounding.
    decode = instrument.calibration()
    assert len(decode) == 24 and instrument.blank not in decode
    for frame, i, sign in product(frames.turns, range(12), (-1, 1)):
        strengths = np.eye(12)[i] * sign
        local = strengths[list(frame)]
        probes = np.eye(13)[:, [frame.index(0), frame.index(1)]]
        matrix = instrument.act(local, probes, instrument.P - instrument.phi)
        expected = instrument.act(
            strengths, np.eye(13)[:, :2], instrument.P - instrument.phi
        )
        assert np.max(abs(matrix - expected[[*frame, 12], :])) < 1e-12
        columns = instrument.expose(frame, strengths, instrument.P)
        common = tuple(frames.move(x, frame, frames.ports) for x in columns)
        assert decode[common] == (i, sign)


@pytest.mark.parametrize("sign", [-1, 1])
def test_signed_word_and_neighbour_control(sign):
    # Read the two actual marked columns, including entries other than the sign.
    s = 53 * sign
    expected = (
        (
            (4096, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, s),
            (0, 4095, 0, 0, 0, -s, 0, s, 0, 0, 0, 0, s),
        ),
        (
            (4095, 0, 0, 0, 0, s, 0, -s, 0, 0, 0, 0, s),
            (0, 4096, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, s),
        ),
    )
    for i, word in enumerate(expected):
        v = sign * np.eye(12)[i]
        assert instrument.expose(frames.ports, v, instrument.P) == word
        assert instrument.expose(frames.ports, v, instrument.phi) == instrument.blank


def test_bracket_corruption(monkeypatch):
    # Keep skew symmetry and all matrix sizes but change one answer.
    changed = instrument.A0.copy()
    changed[0, 1, 2] += 1
    changed[0, 2, 1] -= 1
    monkeypatch.setattr(instrument, "A0", changed)
    monkeypatch.setattr(instrument, "D", changed + instrument.phi * instrument.A1)
    with pytest.raises(AssertionError):
        instrument._brackets()


def test_binary64_is_only_a_pulse_approximation():
    # This functional kills the span for every far-ring coefficient t.
    def witness(m):
        return m[..., 11, 4] + m[..., 0, 1] + m[..., 10, 6]

    a, b = instrument.A0, instrument.A1
    assert not witness(a).any() and not witness(b).any()

    # L([D_0,D_1]) has coefficients -2, -2, 2 in 1, t, t².
    def bracket(x, y):
        return x[0] @ y[1] - y[1] @ x[0]

    assert witness(bracket(a, a)) == -2
    assert witness(bracket(a, b) + bracket(b, a)) == -2
    assert witness(bracket(b, b)) == 2
    # With the exact golden ratio this vanishes. Interpret every stored
    # float as its exact dyadic rational and the same bracket escapes.
    t = Fraction(instrument.phi)
    d = np.vectorize(Fraction, otypes=[object])(instrument.D[:2])
    assert witness(bracket(d, d)) == 2 * (t * t - t - 1) != 0


def test_numerical_generator_is_bound_to_the_exact_pair(monkeypatch):
    changed = instrument.D.copy()
    changed[0, 1, 2] = np.nextafter(changed[0, 1, 2], np.inf)
    changed[0, 2, 1] = -changed[0, 1, 2]
    monkeypatch.setattr(instrument, "D", changed)
    with pytest.raises(AssertionError, match="Pulse generator"):
        instrument._brackets()


def test_command_domain():
    # NumPy can broadcast a singleton over every port. A complex strength
    # can give a nonunitary pulse even when all the generators are skew.
    v = tuple(Fraction(i - 5, 7) for i in range(12))
    probe = np.eye(13, dtype=complex) * (1 + 1j)
    result = instrument.act(v, probe, Fraction(1, 8))
    assert np.allclose(result.conj().T @ result, 2 * np.eye(13), atol=1e-12, rtol=0)
    for bad in ((1,), v[:-1], v + (0,), (1j,) * 12, (np.nan,) * 12):
        with pytest.raises(ValueError):
            instrument.act(bad, probe, 1)
        with pytest.raises(ValueError):
            instrument.expose(frames.ports, bad, instrument.P)
    for bad in (np.inf, 1j, np.nan):
        with pytest.raises(ValueError):
            instrument.act(v, probe, bad)
        with pytest.raises(ValueError):
            instrument.expose(frames.ports, v, bad)
    with pytest.raises(ValueError, match="proper cell turn"):
        instrument.expose(frames.opposite, v, instrument.P)


def test_complete_response():
    data = instrument.check()
    assert (data["dimension"], data["centre"]) == (12, 1)
    assert data["turns"] == 60 and data["brackets"] == 144
    assert data["checked_bins"] == 4056 and data["margin_floor"] >= 0.048040331


def test_competing_hold_family():
    # A full extra phase at the registered exposure is invisible. At half
    # the exposure the phase reverses the two real columns at port zero.
    hold = instrument.P - instrument.phi
    for i, gen in enumerate(instrument.D):
        other = gen + (i == 0) * (2j * np.pi / hold) * np.eye(13)
        assert (np.trace(other) != 0) == (i == 0)
        for sign in (-1, 1):
            for fraction in (0, 0.5, 1):
                t = sign * fraction * hold
                native = instrument.act(np.eye(12)[i], np.eye(13)[:, :2], t)
                alternative = expm(other * t)[:, :2]
                factor = -1 if i == 0 and fraction == 0.5 else 1
                assert np.max(abs(alternative - factor * native)) < 1e-11
                assert np.array_equal(
                    np.rint(instrument.gain * alternative.real),
                    factor * np.rint(instrument.gain * native),
                )


def gram(x, y):
    # A coefficient pair (a,b) denotes a+bφ, with φ²=1+φ.
    x, y = (a.reshape(12, -1).astype(object) for a in (x, y))
    z = y @ y.T
    return x @ x.T + z, x @ y.T + y @ x.T + z


def positive(a, b):
    t = 2 * a + b
    if b == 0:
        return t > 0
    if b > 0:
        return t >= 0 or 5 * b**2 > t**2
    return t > 0 and t**2 > 5 * b**2


def rank(matrix, offset=0, multiplier=1):
    # Compute det(I+tM) by the Newton / Faddeev-LeVerrier recursion.
    # M is real symmetric. Positive coefficients up to degree r and
    # trailing zeros certify PSD, rank r, since no positive t is a root.
    one = np.eye(12, dtype=object)
    a, b = matrix
    x, y = offset * one + multiplier * a, multiplier * b
    p, q = one, 0 * one
    r = 0
    for k in range(1, 13):
        z = y @ q
        u, v = x @ p + z, x @ q + y @ p + z
        c, e = divmod(u.trace(), k)
        d, f = divmod(v.trace(), k)
        assert e == f == 0 and type(c) is type(d) is int
        if (c, d) != (0, 0):
            assert positive(c, d) and r == k - 1
            r = k
        p, q = c * one - u, d * one - v
    assert not p.any() and not q.any()
    return r


def test_probe_ranks_and_bounds():
    instrument._brackets()
    a, b = instrument.A0, instrument.A1
    for v in (a, b):
        assert not v[:, :12, :12].sum(axis=0).any()
        assert not v[:, :12, :12].sum(axis=1).any()
    assert (a[:, 12, :12] == 1).all() and not b[:, 12, :12].any()
    full = gram(a, b)
    angular = gram(a[:, :12, :12], b[:, :12, :12])
    assert rank(full) == 12 and rank(angular) == 11
    assert rank(angular, 50, -1) == 12
    tally = Counter()
    for i in range(12):
        assert rank(gram(a[:, :, i], b[:, :, i])) == 9
        tally["single_rank_9"] += 1
    for i, j in combinations(range(12), 2):
        x, y = a[:, :, [i, j]], b[:, :, [i, j]]
        pair = gram(x, y)
        if instrument.opposite[i] == j:
            assert rank(pair) == 9
            assert np.array_equal(x[i], x[j]) and np.array_equal(y[i], y[j])
            tally["opposite_pair_rank_9"] += 1
        else:
            # Adjacent probes have a stronger bound than distance-two probes.
            assert rank(pair, -1) == 12
            limit = 16 if j in instrument.R[i] else 18
            assert rank(gram(x[:, :12], y[:, :12]), limit, -1) == 12
            tally["other_pair_rank_12"] += 1
    assert tally == {
        "single_rank_9": 12,
        "opposite_pair_rank_9": 6,
        "other_pair_rank_12": 60,
    }
    # The bound for neighbours really fails for a distance-two pair.
    bad = np.array([0, 0, 0, 0, -1, -1, 1, 1, -2, 2, 0, 0], dtype=object)
    u, v = gram(a[:, :12, [0, 2]], b[:, :12, [0, 2]])
    assert (bad @ u @ bad, bad @ v @ bad) == (84, 72)
    assert positive(84 - 16 * (bad @ bad), 72)


def test_distinguishability_margin():
    assert instrument.gain == 4096
    p = Fraction(str(instrument.PIXEL_AREA))
    lo, hi = Fraction(129, 10000), Fraction(13, 1000)
    assert 1 < p - hi and (p - hi) ** 2 < 1 + p - hi and (p - lo) ** 2 > 1 + p - lo
    radius = Fraction(7, 2)
    assert radius**2 > 12 and 2 * hi * 12 * radius < 3
    assert Fraction(17, 4) ** 2 > 18
    factor = 1 - hi * radius * (5 + 5 * Fraction(17, 4)) / 2
    margin = instrument.gain * lo * factor
    assert margin > 21 and margin**2 > 26 * 4**2
    assert factor == Fraction(1289, 3200)
    assert margin == Fraction(332562, 15625)


def test_opposite_probe_failure():
    a, b = instrument.A0, instrument.A1
    assert instrument.opposite[0] == 3
    pulse = np.eye(12)[3] - np.eye(12)[0]
    columns = instrument.act(pulse, np.eye(13), instrument.P - instrument.phi)
    rounded = np.rint(instrument.gain * (columns - np.eye(13))).astype(int)
    peaks = [int(abs(rounded[:, j]).max()) for j in range(12)]
    assert peaks[0] == peaks[3] == 0 and peaks[1] == 87
    # Check all bins independently for the deliberate wiring failure.
    with ctx.workprec(160):
        phi = (1 + arb(5).sqrt()) / 2
        generator = (
            arb_mat((a[3] - a[0]).tolist()) + arb_mat((b[3] - b[0]).tolist()) * phi
        )
        exact = (generator * (arb(str(instrument.PIXEL_AREA)) - phi)).exp()
        for i, j in np.ndindex(13, 13):
            diff = instrument.gain * (exact[i, j] - int(i == j)) - int(rounded[i, j])
            assert abs(diff) < arb(1) / 2
    for f in instrument.turns:
        measured = instrument.expose(f, pulse, instrument.P)
        expected = tuple(
            tuple(map(int, np.rint(instrument.gain * columns[[*f, 12], j])))
            for j in (0, 1)
        )
        assert measured == expected
