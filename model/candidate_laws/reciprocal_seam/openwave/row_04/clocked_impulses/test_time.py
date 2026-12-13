"""Independent face SVD, oscillator columns, counting checks and signed delays."""

from decimal import Decimal, localcontext
from math import factorial, comb
import json
import numpy as np
from scipy.linalg import sinm
from . import measure as m
import pytest

DATA = json.loads(m.FILE.read_bytes())
UNIT = DATA["unit"]


@pytest.mark.xfail(strict=False, reason="signs are scores rounded to integers; another BLAS moves some by one unit")
def test_replay():
    assert m.run() == DATA


def test_reachable_signed_sums():
    # Bit k is the exact sum k-centre. No truncation within ten additions.
    delays = [x["delay"] for x in DATA["trials"]]
    assert delays == [1 << j for j in range(18)]
    n = 262146
    centre = 10 * max(delays)
    points = 1 << centre
    cost = np.full(n, 11)
    for k in range(11):
        raw = ((points >> centre) & ((1 << n) - 1)).to_bytes((n + 7) // 8, "little")
        reached = np.unpackbits(np.frombuffer(raw, dtype="uint8"), bitorder="little")[
            :n
        ].astype(bool)
        cost[reached & (cost > k)] = k
        previous = points
        for delay in delays:
            points |= (previous << delay) | (previous >> delay)
    assert cost.max() == 10 and cost[-1] == 3
    np.testing.assert_array_equal(cost, m.costs(n - 1))
    assert np.bincount(cost).tolist() == DATA["histogram"]
    assert cost.argmax() == DATA["first"]
    assert all(t["terms"] == cost[t["age"]] for t in DATA["direct"])


def test_binomial_and_bounds():
    with localcontext() as ctx:
        ctx.prec = 55
        bank = DATA["trials"]
        assert sum(t["dark"] for t in bank) == 2
        assert sum(t["flashes"] for t in bank) == 525769130
        assert DATA["attempts"] == 2**32
        cut = Decimal(1) / 1800
        for t in bank:
            n, r = t["flashes"], t["dark"]
            assert 0 <= r <= n <= 2**32
            # Direct lower tail at two consecutive points on the published grid.
            for shift in (0, 1):
                p = Decimal(t["upper"] - shift) / UNIT
                cdf = sum(comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(r + 1))
                assert (cdf > cut) == bool(shift)
        # Squared odd oscillator coefficients. Carry extra digits through
        # the subtraction of nearly equal amplitudes.
        powers = [
            Decimal((8 - 2**n) ** 2) / (64**n * factorial(n)) for n in range(1, 43, 2)
        ]
        p = powers[0] / sum(powers)
        u = (2 - 2 * p.sqrt()).sqrt()
        assert p > Decimal("0.999999992")
        a = Decimal(DATA["allowance"]) / UNIT
        assert a == Decimal("0.0000005")
        for k, e in [
            ("sample", a + Decimal(max(x["upper"] for x in bank)) / UNIT),
            ("exact", a + Decimal("1e-8")),
        ]:
            delta = 10 * (104 * e).sqrt() + 2 * u
            assert 0 < Decimal(DATA[k]["error"]) / UNIT - delta < Decimal("1e-10")
            for key, b in [("one", Decimal(0)), ("prepared", Decimal(".0137").sqrt())]:
                diff = 1 - (b + delta) ** 2 - Decimal(DATA[k][key]) / UNIT
                assert 0 < diff < Decimal("1e-10")
        assert (
            DATA["sample"]["one"] / UNIT > 0.9912
            and DATA["sample"]["prepared"] / UNIT > 0.9556
        )


def chart():
    # Diagonalise the area-scaled boundary directly, independent of the
    # covariance diagonalisation and the implementation's face Gram matrix.
    t, c, area, _, _, digest = m.clock.src.chart(1, False)
    assert digest == DATA["archive_sha256"]
    left, s, _ = np.linalg.svd(c.toarray() / np.sqrt(area), full_matrices=False)
    assert s[-1] < 1e-12 < s[-2]
    U = left[:, :26][:, ::-1]
    k = s[:26][::-1] ** 2
    nu = np.sqrt(k * (1 - k / 36))
    gains = 9 * k / nu
    np.testing.assert_allclose(gains, np.array(DATA["gain"]) / UNIT, atol=2e-12, rtol=0)
    theta = np.arctan2(nu / 3, 1 - k / 18)
    return (
        t.seams,
        U * np.sqrt(gains),
        theta,
        (nu - 1j * k / 6) * U / np.sqrt(36 * nu * k),
    )


def columns():
    # Matrix sines on a 24-level oscillator with vacuum input.
    a = np.diag(np.sqrt(np.arange(1, 24)), 1)
    first, second = [sinm(t * (a + a.T))[:, 0] for t in (1 / 8, 1 / 4)]
    # Derive the cancellation ratio by observing the third level.
    ratio = second[3] / first[3]
    pair = (ratio * first - second) / (ratio + 1)
    assert abs(pair[3]) < 1e-15 and abs(first[3]) > 1e-4
    for x, key, cond in [
        (pair, "launch", "conditional"),
        (first, "single_launch", "single"),
    ]:
        assert np.max(abs(x[::2])) < 1e-14
        norm = np.vdot(x, x).real
        assert abs(norm - DATA[key] / UNIT) < 1e-12
        assert abs(abs(x[1]) ** 2 / norm - DATA[cond] / UNIT) < 1e-12
    return [abs(x / np.linalg.norm(x)) ** 2 for x in (pair, first)]


def test_timing_and_dephasing():
    _, _, theta, _ = chart()
    weights, _ = columns()
    clock = json.loads(m.clock.FILE.read_bytes())
    programmed = np.array(clock["angles"]) / clock["unit"]
    assert abs(np.mean(np.sin(programmed / 2) ** 2) - DATA["stop"] / UNIT) < 1e-12
    for t in DATA["trials"]:
        phase = t["delay"] * (programmed - np.outer(np.arange(len(weights)), theta))
        # Square actual port amplitudes before summing orthogonal occupations.
        dark = weights @ np.sin(phase / 2) ** 2
        np.testing.assert_allclose(
            weights @ np.sin(phase), np.array(t["signs"]) / UNIT, atol=1e-9, rtol=0
        )
        assert abs(dark.mean() - t["mean"] / UNIT) < 1e-12
        assert abs(dark.max() - t["worst"] / UNIT) < 1e-12
        assert dark.max() < 1e-8
        # A line-specific orthogonal time mark leaves every population intact.
        dark[0] = 0.5
        assert dark.mean() >= 1 / 52 and max(dark[1:]) < 1e-8
    assert abs(DATA["one_mark"] / UNIT - 1 / 52) < 1e-12


def test_local_packet():
    seams, F, theta, _ = chart()
    _, weights = columns()
    ok = np.linalg.norm(F, axis=1) > 1e-8
    edges = [x for x, yes in zip(seams, ok, strict=True) if yes]
    assert len(edges) == 101
    F = F[ok] / np.linalg.norm(F[ok], axis=1)[:, None]
    indices = [edges.index(tuple(x)) for x in [*DATA["contacts"], DATA["receiver"]]]
    home = F[indices[-1]]
    marked = [v @ np.diag(v**2) @ v for v in F]
    np.testing.assert_allclose(
        [min(marked), max(marked)], np.array(DATA["marked"]) / UNIT, atol=1e-12, rtol=0
    )
    for t in DATA["direct"]:
        z = F @ (home * np.exp(-1j * t["age"] * theta))
        p = abs(np.polynomial.polynomial.polyval(z, weights)) ** 2
        if not t["age"]:
            initial = p
            assert p[edges.index((40, 56))] > 1 - 1e-12
        assert np.count_nonzero(abs(p - initial) > 1e-6) == t["changed"]
        assert abs(max(p) - t["largest"] / UNIT) < 1e-9
        assert abs(max(p) - p[edges.index(tuple(t["edge"]))]) < 1e-9
        np.testing.assert_allclose(
            p[indices], np.array(t["sites"]) / UNIT, atol=1e-9, rtol=0
        )


def test_two_particle_transfer():
    # Direct ordered two-particle amplitude tensor in the symmetric subspace.
    seams, _, _, gain = chart()
    a, b = [3 * gain[seams.index(tuple(e))] for e in DATA["contacts"]]
    for t in DATA["threshold"]:
        i, j = t["source"] - 1, t["out"] - 1
        u = np.eye(26)[i]
        for k, sign in enumerate([1, -1]):
            one = two = 0.0
            for d in [a * 0, a, b * sign, a + sign * b]:
                vac = np.exp(-np.vdot(d, d).real / 2)
                single = vac * (u - d[i].conjugate() * d)
                amp = (
                    vac
                    * (
                        np.outer(u, d)
                        + np.outer(d, u)
                        - d[i].conjugate() * np.outer(d, d)
                    )
                    / np.sqrt(2)
                )
                one += abs(single[j]) ** 2 / 4
                two += np.vdot(amp, amp).real / 4
            assert abs(one - t["ordinary"][k] / UNIT) < 1e-12
            assert abs(one + two - t["reset"][k] / UNIT) < 1e-12
            assert one < 5e-6 and two > 0.03
