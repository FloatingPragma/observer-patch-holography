"""Check the monitors by summing paths without a sector matrix or gate exponential."""

from collections import defaultdict
from cmath import exp
from math import cos, hypot, pi, sin
import json

import numpy as np
import pytest

from . import pair_chart as h

r = h.r
EDGES = [(0, 2), (4, 5), (0, 1), (2, 4), (3, 5)]


def evolve(field):
    # A path carries three complex coefficients for the three vacancy launches.
    state = {}
    for j, vacancy in enumerate((0, 2, 3)):
        word = tuple(
            0 if i == vacancy else 4 if i in (0, 2, 3) else 5 for i in range(6)
        )
        state[word, (field, field, -field, -field, -field)] = np.eye(3)[j]
    for step in range(90):
        for k, (a, b) in enumerate(EDGES):
            result = defaultdict(lambda: np.zeros(3, dtype=complex))
            for (w, e), x in state.items():
                v = e[k]
                if w[a] == w[b] or (k < 2) != (step % 2 == 0):
                    result[w, e] += exp(-1j * v * v / 108) * x
                    continue
                v1 = v + 3 * ((w[a] == 5) - (w[b] == 5))
                delta = (v1**2 - v * v) / 216
                d = hypot(pi / 4, delta)
                z = x * exp(-1j * (pi / 4 + (v1**2 + v * v) / 216))
                result[w, e] += z * (cos(d) + 1j * delta * sin(d) / d)
                out = list(w)
                out[a], out[b] = w[b], w[a]
                result[tuple(out), e[:k] + (v1,) + e[k + 1 :]] += (
                    z * 1j * pi / 4 * sin(d) / d
                )
            state = result
        yield state


def operator(state, name):
    a, b = map(int, name)
    effect = np.zeros((3, 3), complex)
    for (w, e), x in state.items():
        if w[a] != 0 or w[b] != 4:
            continue
        v = list(w)
        v[a], v[b] = 4, 0
        odd = x - state.get((tuple(v), e), 0)
        effect += np.outer(odd.conj(), odd) / 2
    return effect


@pytest.fixture(scope="module")
def records():
    key, _ = r.v.find(r.md.GROUP)
    return [h.taps(key, f) for f in r.v.FIELDS]


def test_independent_paths_and_blank(records):
    for data, field in zip(records, r.v.FIELDS, strict=True):
        for n, state in enumerate(evolve(field), 1):
            for pair in h.TESTS:
                if n not in data[pair]:
                    continue
                a = operator(state, pair)
                np.testing.assert_allclose(a, data[pair][n], atol=2e-13, rtol=0)
                np.testing.assert_allclose(a @ r.S, 0, atol=2e-13)
                assert np.linalg.eigvalsh(a).max() <= 1 + 1e-12


def test_hidden_fields_and_unseen_preparations(records):
    saved = json.loads(h.OUT.read_bytes())
    assert (
        saved["manifest_sha256"]
        == h.sha256(h.MANIFEST.read_bytes()).hexdigest()
        == r.v.o.ci.g.PIN
    )
    pilots = h.examples()
    rnd = np.random.default_rng(63)
    for name in h.STOPS:
        s = saved["pairs"][name]
        result = h.observe(records, name)
        for item in (
            "columns",
            "mass_weights",
            "inverse_infinity",
            "minimum_singular",
            "total_infinity",
            "mass_divisor",
        ):
            np.testing.assert_allclose(result[item], s[item], rtol=2e-9, atol=1e-11)
        a = np.array(s["columns"])
        assert np.linalg.svd(a, compute_uv=False)[-1] > 0.006
        np.testing.assert_allclose(
            s["mass_weights"] @ a, np.tile([1, 0, 0, 0], 2), atol=2e-12
        )
        assert min(s["mass_weights"]) > 0.06
        for k, v in pilots.items():
            x = np.concatenate([r.coordinates(r.Q.T @ b @ r.Q) for b in v])
            for item, expected in result["trials"][k].items():
                np.testing.assert_allclose(
                    s["trials"][k][item], expected, atol=2e-11, rtol=0
                )
            np.testing.assert_allclose(s["trials"][k]["split"], x, atol=2e-11, rtol=0)
            np.testing.assert_allclose(
                s["trials"][k]["held"], s["trials"][k]["prediction"], atol=1e-12
            )
        for _ in range(8):
            raw = rnd.normal(size=(2, 3)) + 1j * rnd.normal(size=(2, 3))
            arms = list(map(r.pure, raw / np.linalg.norm(raw)))
            p = h.rates(records, name, h.STOPS[name], arms)
            x = np.linalg.solve(a, p)
            np.testing.assert_allclose(
                x,
                np.r_[tuple(r.coordinates(r.Q.T @ b @ r.Q) for b in arms)],
                atol=3e-12,
            )
            np.testing.assert_allclose(
                h.calibration(records, "24", h.TESTS["24"]) @ x,
                h.rates(records, "24", h.TESTS["24"], arms),
                atol=2e-12,
            )


def test_losing_sector_and_phase_information(records):
    s = h.examples()
    np.testing.assert_allclose(sum(s["cross"]), sum(s["reverse"]))
    for name in h.STOPS:
        u, v = [
            h.rates(records, name, h.STOPS[name], s[key])
            for key in ("cross", "reverse")
        ]
        assert max(abs(u - v)) > 0.019
        # Seven questions leave at least a line of indistinguishable inputs.
        a = h.calibration(records, name, h.STOPS[name])
        null = np.linalg.svd(a[:-1])[2][-1]
        x0 = np.tile([0.25, 0.0, 0.0, 0.0], 2)
        x, y = x0 + 0.1 * null, x0 - 0.1 * null
        np.testing.assert_allclose(a[:-1] @ x, a[:-1] @ y, atol=1e-13)
        assert abs(a[-1] @ (x - y)) > 0.001
        for z in (x, y):
            for b in z.reshape(2, 4):
                assert np.linalg.norm(b[1:]) < b[0] < 0.5


def test_third_pair_rank_control(records):
    third = h.short(records)
    stored = json.loads(h.OUT.read_bytes())["third"]
    for field, data in zip(r.v.FIELDS, records, strict=True):
        row = third[str(field)]
        for k, v in row.items():
            np.testing.assert_allclose(v, stored[str(field)][k], rtol=1e-9, atol=1e-12)
        assert np.max(abs(data["24"][1])) < 1e-14
        assert row["normalized"][0] > 0.999999
        assert np.linalg.matrix_rank(row["columns"]) == 4
        for j, n in enumerate(row["writes"]):
            a = r.Q.T @ data["24"][n] @ r.Q
            assert np.linalg.det(a).real == pytest.approx(row["determinant"][j])
