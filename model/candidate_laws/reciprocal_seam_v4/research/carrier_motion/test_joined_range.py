"""Independent sign, timing, rigidity and minimum tests for the two surveys."""

from functools import cache
from itertools import combinations
from math import pi

import networkx as nx
import numpy as np
import pytest

from ...charts import booked_generators
from . import joined_motion as motion
from . import joined_range as r
from . import ruler_source
from .registration import digest
from .test_motion import same, saved

LAYERS = (("BC", "GI"), ("BF", "CD"), ("AB", "DE"), ("DG",), ("GH",))
TREE = nx.Graph([tuple(e) for layer in LAYERS for e in layer])


@cache
def turns():
    arc = ruler_source.read()
    assert set(ruler_source.check(arc)) == {e for layer in LAYERS for e in layer}
    counts = saved("joined_ranges")
    assert digest(ruler_source.FILE) == counts["registration_sha256"]
    assert counts["holders"] == dict(zip(r.NAMES, arc["names"], strict=True))
    p = booked_generators()[:, :3, :3]
    out = {}
    for a in r.NAMES:
        for port, b, *_ in arc["facts"][r.NAMES.index(a)][4]:
            if b in arc["names"]:
                out[a + r.NAMES[arc["names"].index(b)]] = p[port]
    return out


@cache
def early(i, j, side, reverse=False):
    """Propagate the first influence at every contact in time order.
    A second encounter of two touched sites cannot supply a new front.
    Check this without using the simulator's visit list or gain."""
    eye = np.broadcast_to(np.eye(3), (12, 3, 3))
    if i == j:
        return 0, np.ones(12)
    via = nx.shortest_path(TREE, i, j)[1]
    slot = next(
        t for t, layer in enumerate(LAYERS) if any(set(e) == {i, via} for e in layer)
    )
    touched = {i: (0, eye)}
    w = np.exp(1j * pi * np.arange(12) / 6)[:, None, None]
    for t in range(25):
        for edge in LAYERS[(t + slot) % 5]:
            a, b = edge
            if b in touched:
                a, b = b, a
            if a not in touched:
                continue
            if b in touched:
                touched[a] = touched[b] = None
                continue
            assert touched[a] is not None
            k, product = touched[a]
            left = a in side
            p = turns()[a + b if left else b + a]
            u = eye + (w - 1) * p + (w.conj() - 1) * p.conj()
            if (not left) != (reverse and edge == "DG"):
                u = u.conj().swapaxes(1, 2)
            touched[a] = (k + 1, product)
            touched[b] = (k + 1, u @ product)
            if b == j:
                v = np.trace(u @ product, axis1=1, axis2=2) / 3
                assert abs(v.imag).max() < 1e-12
                return k + 1, v.real
    raise AssertionError("no signal")


def estimate(v):
    # Differentiate the real Fourier coefficients instead of forming
    # the detector lottery. Frequency six cannot be present.
    fourier = np.fft.fft(v) / 12
    assert abs(fourier[6]) < 1e-12
    return 3 * sum(m * m * fourier[m].real for m in range(1, 6))


def test_spectrum_and_interpolation():
    theta = pi * np.arange(12) / 6
    for m in range(6):
        assert abs(estimate(np.cos(theta) ** m) - 1.5 * m) < 1e-12
        assert abs(estimate(np.sin(m * theta))) < 1e-12
    axes = []
    for p in turns().values():
        axes.append(p - p.conj())
    gram = np.einsum("iab,jba->ij", axes, axes).real / 2
    assert np.max(np.minimum(abs(abs(gram) - 1), abs(abs(gram) - r.Q))) < 1e-12
    for m in range(2, 6):
        allowed = list(map(r.norm, r.alphabet(m)))
        assert min(np.diff(allowed)) > 0.16 > 2 * r.ERR
        with pytest.raises(ValueError, match="Unresolved"):
            r.identify((allowed[0] + allowed[1]) / 2, m)


def test_every_signed_reading_and_gain():
    old = saved("joined_ranges")
    data = saved("joined_motion")
    forecast = saved("joined_forecast")
    assert digest(r.PLAN) == motion.PIN == data["forecast_sha256"]
    assert digest(r.PULSE) == forecast["previous_sha256"]
    assert digest(r.DATA) == forecast["ranges_sha256"]
    assert old["sampling_seed"] != data["sampling_seed"]
    for side in r.SIDES:
        combined = {**old["signed"][side], **data["held"][side]}
        assert set(combined) == set(r.ALL) and len(data["held"][side]) == 17
        for e, (k, a, b) in combined.items():
            i, j = e if side == r.SIDES[0] else e[::-1]
            gain, v = early(i, j, side)
            assert gain == k
            n = 2 ** (28 + 2 * k)
            s = estimate(v)
            predicted = np.array([1, (4 * s - 73) / 143])
            assert (
                abs(2**k * (2 * np.array([a, b]) / n - 1) - predicted).max() < 0.00061
            )
            assert abs(s - r.norm(forecast["surveys"][side]["squared"][e])) < 1e-12
            assert abs(r.readout([k, a, b]) - s) < r.ERR
        k, a, b = data["controls"][side]["CI"]
        k0, v = early("C", "I", side)
        assert k0 == k
        assert (
            abs(2**k * (2 * np.array([a, b]) / 2 ** (28 + 2 * k) - 1) - v[[3, 9]]).max()
            < 0.00061
        )
        bad = data["controls"][side]["FI_reverse_DG"]
        k, v = early("F", "I", side, True)
        assert bad[0] == k and abs(estimate(v) - r.readout(bad)) < r.ERR
        assert abs(estimate(v) - (5 - 4 * r.Q)) < 1e-12


def test_exact_choices_and_missing_leaf():
    data = saved("joined_ranges")
    survey = saved("joined_forecast")["surveys"][r.SIDES[0]]
    d = r.squared(survey["squared"])
    xyz = motion.points(d, "GDHI", d)
    local = set(data["local"])
    assert all(
        np.isclose(d[tuple(motion.index(e))], 1 if TREE.has_edge(*e) else 2 + 2 * r.Q)
        for e in local
    )
    assert sorted(survey["all_FI_options"]) == sorted(
        [[1, 0]] + [[5, 4]] * 2 + [[9, 8]] * 3 + [[11, 10], [13, 12]]
    )
    unknown = set(r.ALL) - local
    assert set(unknown) == set(saved("joined_forecast")["unused"]) | {"FI"}
    changed = {}
    for end in "AFEHI":
        idx = r.NAMES.index(end)
        a, b, c = [xyz[r.NAMES.index(e.replace(end, ""))] for e in local if end in e]
        normal = np.cross(b - a, c - a)
        z = xyz.copy()
        z[idx] -= 2 * normal * ((z[idx] - a) @ normal) / (normal @ normal)
        residual = abs(((z[:, None] - z) ** 2).sum(axis=2) - d)
        changed[end] = {e for e in r.ALL if residual[tuple(motion.index(e))] > 1e-10}
        assert changed[end] and not changed[end] & local and residual.max() > 0.2
    for extra in combinations(unknown, 2):
        free = set("AFEHI") - set("".join(extra))
        assert free and all(not changed[k].intersection(extra) for k in free)
    assert np.linalg.matrix_rank(xyz - xyz[0]) == 3
    x = np.array(survey["centred_at_B"])
    assert set(x.sum(axis=1)) == {0, 1}
    assert np.allclose(x @ r.GRAM @ x.T, (d[:, 1, None] + d[1] - d) / 2)


def test_three_ranges_fail_for_some_mixtures():
    d = r.squared(saved("joined_forecast")["surveys"][r.SIDES[0]]["squared"])
    x = motion.points(d, "BACF", d)
    for ids in combinations(range(9), 3):
        constraints = np.column_stack((np.ones(9), d[:, ids]))
        # Produce two positive ensembles with identical three readings.
        z = x - constraints @ np.linalg.lstsq(constraints, x, rcond=None)[0]
        delta = z[:, np.argmax(np.linalg.norm(z, axis=0))]
        delta = delta / (18 * abs(delta).max())
        a, b = 1 / 9 + delta, 1 / 9 - delta
        assert np.all(a > 0) and np.all(b > 0)
        assert abs((a - b) @ constraints).max() < 1e-11
        assert np.linalg.norm((a - b) @ x) > 0.01


def test_motion_without_the_prediction_table():
    # Direct local partial exchanges on the nine single-mark amplitudes.
    # The common electric phase cancels in a terminal yes/no test.
    raw = saved("joined_motion")
    z = np.eye(9, dtype=complex)[0]
    expected = []
    for t in range(17):
        expected.append(abs(z) ** 2)
        for e in LAYERS[t % 5]:
            i, j = motion.index(e)
            z[[i, j]] = (1 - 1j) * z[[i, j]] / 2 + (1 + 1j) * z[[j, i]] / 2
    for side, anchors in zip(r.SIDES, r.ANCHORS, strict=True):
        s = np.array(
            [[estimate(early(i, j, side)[1]) for j in r.NAMES] for i in r.NAMES]
        )
        for i, (k, _) in raw["pools"][side].items():
            assert k == max(early(i, j, side)[0] for j in r.NAMES)
        m = motion.pooled(raw["pools"][side])
        assert np.max(abs(m - expected @ s)) < r.MOVING
        x = motion.points(s, anchors, s)
        mu = motion.points(s, anchors, m)
        assert np.linalg.norm(mu - expected @ x, axis=1).max() < 0.0214
        mask = sorted(set(range(9)) - set(motion.index(anchors)))
        m[:, mask] = np.nan
        assert np.array_equal(mu, motion.points(s, anchors, m))
    report = motion.run()
    same(report, saved("joined_report"))
    for item in report["surveys"].values():
        assert item["max_held_error"] < 0.00345
        assert item["pulse_forecast_error"] < 0.00137
        assert item["fixed"]["largest_held_error"] < 0.00537
        assert max(item["velocity_error_limits"]) < 0.0432
    assert report["maximum_differences"]["means"] < 0.00346
    assert report["maximum_differences"]["velocities"] < 0.00303


def test_plane_population_uses_three_receivers():
    data = saved("joined_motion")
    target = np.array([float(i in "ACEFG") for i in r.NAMES])
    for side, triple in zip(r.SIDES, ["BAG", "DEF"], strict=True):
        d = r.squared(saved("joined_forecast")["surveys"][side]["squared"])
        # One point mass per station checks all mixtures by linearity.
        for estimate in motion.population(side, d, d):
            assert np.allclose(estimate, target)
        m = motion.pooled(data["pools"][side])
        height = motion.population(side, d, m)[1]
        m[:, motion.index(set(r.NAMES) - set(triple))] = np.nan
        assert np.array_equal(height, motion.population(side, d, m)[1])
        result = saved("joined_report")["surveys"][side]["height_comparison"]
        assert result["four"]["max_difference"] < 0.01465
        assert result["three"]["max_difference"] < 0.01631
        for a, b in combinations(range(9), 2):
            mat = np.column_stack((np.ones(9), d[:, a], d[:, b]))
            residual = target - mat @ np.linalg.lstsq(mat, target, rcond=None)[0]
            assert np.linalg.norm(residual) > 0.1
