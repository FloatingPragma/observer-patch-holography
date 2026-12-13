"""Check every exterior recording, absolute reference and probe combination."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import mixed_scale as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DATA)


def test_separate_circulations_and_balance():
    chart = DATA["chart"]
    edges = list(m.collapse.vacuum.modes()[0].seams)

    def account(entries):
        a = np.zeros(len(edges), int)
        for i, j, x in entries:
            a[edges.index(tuple(sorted([i, j])))] += x if i < j else -x
        return a

    def divergence(a):
        out = np.zeros(80, int)
        for (i, j), x in zip(edges, a, strict=True):
            out[i] += x
            out[j] -= x
        return out

    for length, g in DATA["guides"].items():
        n = int(length)
        base = account(chart["exterior"] + [[i, j, -2] for i, j in m.EDGES[n - 1 :]])

        def loop_set(u, paths):
            terms = []
            for k, path in paths:
                assert (path[-1], path[0]) == m.EDGES[k - 1]
                terms.extend((i, j, u[k - 1]) for i, j in pairwise(path))
            return account(terms)

        for panel in [
            *g["panels"].values(),
            dict(
                a=[0, 0, 1] + [0] * (n - 4),
                b=[0] * (n - 1),
                closures=g["calibration"]["bypass"],
            ),
        ]:
            left, right = [
                loop_set(panel[key], panel["closures"]) for key in ("a", "b")
            ]
            assert not np.any(left * right)
            for x, y in m.SIGNS:
                ext = base + left * x + right * y
                active = x * np.array(panel["a"]) + y * np.array(panel["b"])
                if "corners" in panel:
                    ix = m.SIGNS.index((x, y))
                    assert ext @ ext == panel["corners"][ix]["external_square"]
                for j in range(n):
                    path = account(
                        [
                            (s, t, (2 if k < j else -2) + active[k])
                            for k, (s, t) in enumerate(m.EDGES[: n - 1])
                        ]
                    )
                    assert not np.any(path * ext)
                    expected = np.zeros(80, int)
                    expected[list(m.GUIDE)] = 1
                    expected[m.GUIDE[j]] = -3
                    for site, q in chart["exterior_charges"]:
                        expected[site] = q
                    np.testing.assert_array_equal(divergence(ext + path), expected)


def rotations(u, prices):
    # Full sharp squares and analytic pair rotations in direct visit order.
    n = len(u) + 1
    fields = 2 * np.where(np.arange(n)[:, None] >= np.arange(1, n), 1, -1) + u
    d = (fields**2).sum(axis=1) / 108
    f = np.eye(n, dtype=complex)
    schedule = np.zeros(n, int)
    g = np.pi / 4
    for k in np.argsort(prices[: n - 1]):
        a, b = k, k + 1
        step = max(schedule[a], schedule[b])
        for i in (a, b):
            f[i] *= np.exp(-1j * (step - schedule[i]) * d[i])
            schedule[i] = step + 1
        delta = (d[a] - d[b]) / 2
        w = np.hypot(g, delta)
        h = np.array([[delta, -g], [-g, -delta]])
        turn = np.cos(w) * np.eye(2) - 1j * np.sin(w) * h / w
        f[[a, b]] = np.exp(-1j * (g + (d[a] + d[b]) / 2)) * turn @ f[[a, b]]
    assert max(schedule) == 3
    f *= np.exp(-1j * (3 - schedule) * d)[:, None]
    return f, d[0]


@pytest.mark.parametrize("n", [6, 12])
def test_rebuild(n):
    chart = DATA["chart"]
    guide = DATA["guides"][str(n)]
    cal = guide["calibration"]
    assert abs(cal["g"] - np.pi / 4) < 1e-12 and abs(cal["chi"] - 1 / 108) < 1e-12
    expected = np.pi / 2 - 2 * np.arcsin(np.cos(np.pi / n) / np.sqrt(2))
    assert abs(cal["gap"] - expected) < 1e-12
    for name, panel in guide["panels"].items():
        a, b = np.array(panel["a"]), np.array(panel["b"])
        assert not np.any(a * b)
        theta = 0
        endpoints = {}
        for row in panel["corners"]:
            x, y = row["x"], row["y"]
            f, start = rotations(x * a + y * b, chart["priorities"])
            endpoints[x, y] = f[0, 0] * np.exp(-3j * row["external_square"] / 108)
            relative = f * np.exp(3j * start)
            spectrum = np.sort(
                (-np.angle(np.linalg.eigvals(relative)) + 1) % (2 * np.pi) - 1
            )
            np.testing.assert_allclose(spectrum, row["angles"], atol=2e-12, rtol=0)
            theta += x * y * spectrum[0]
            actual = (2 * np.array(row["ports"]) - 1) @ [1, 1j]
            computed = [
                np.linalg.matrix_power(relative, t)[0, 0] for t in [*range(37), 43]
            ]
            np.testing.assert_allclose(actual, computed, rtol=0, atol=2e-13)
        assert abs(theta - panel["mixed"]) < 1e-12
        for pulse in (0, 0.0025) if name == "middle" else (0,):
            target = panel["scalar_control"] if pulse else panel
            for y, ports in zip((-1, 1), target["cross_ports"], strict=True):
                left, right = [
                    endpoints[x, y] * np.exp(-3j * x * y * pulse) for x in (-1, 1)
                ]
                c = left.conjugate() * right
                base = sum(ports[:2]) / 4
                np.testing.assert_allclose(
                    [base + c.real / 2, base + c.imag / 2], ports[2:], atol=1e-13
                )
            assert abs(target["mixed"] - theta - 12 * pulse) < 1e-12


def test_hold_and_regroup():
    a, b = [DATA["guides"][str(n)]["panels"] for n in (6, 12)]
    for k in ("broad", "middle", "fine"):
        assert abs(a[k]["mixed"] - b[k]["mixed"]) < 1e-12
        assert abs(a[k]["per_norm"] - 2 * b[k]["per_norm"]) < 1e-12
    x, y = a["middle"], a["regrouped"]
    np.testing.assert_array_equal(np.add(x["a"], x["b"]), np.add(y["a"], y["b"]))
    assert abs(x["mixed"] - y["mixed"]) > 0.14
    assert np.linalg.norm(x["a"]) == np.linalg.norm(y["b"])
    assert np.linalg.norm(x["b"]) == np.linalg.norm(y["a"])


def test_endpoint_resolution():
    panel = DATA["guides"]["12"]["panels"]["broad"]
    row = min(panel["corners"], key=lambda r: r["gram_minimum"])
    p = np.array(row["ports"])[:-1]
    rng = np.random.default_rng(32)

    def matrices(raw):
        z = (2 * raw - 1) @ [1, 1j]
        bank = np.r_[z, z[-1:0:-1].conj()]
        i = np.arange(36)
        return [bank[i - i[:, None] + k] for k in (0, 1)]

    w, q = np.linalg.eigh(matrices(p)[0])
    basis = q[:, -12:] / np.sqrt(w[-12:])
    for _ in range(8):
        T, A = [
            basis.conj().T @ mat @ basis
            for mat in matrices(p + 1e-8 * rng.choice([-1, 1], p.shape))
        ]
        roots = np.linalg.eigvals(np.linalg.solve(T, A))
        angles = np.sort((-np.angle(roots) + 1) % (2 * np.pi) - 1)
        assert max(abs(angles - row["angles"])) < 0.000227


def test_pure_wave_subtraction_and_price():
    # A pure-wave reversal needs the one remaining edge at holder 32 twice.
    _, exterior = m.wiring()
    assert set(exterior[32]) == {70}
    for n, scale in [(6, 1), (12, 2)]:
        panels = DATA["guides"][str(n)]["panels"]
        even = {}
        reversed_part = {}
        external = {}
        waves = {}
        for name, p in panels.items():
            waves[name] = v = np.add(p["a"], p["b"])
            rows = {(c["x"], c["y"]): c for c in p["corners"]}
            plus, minus = rows[1, 1], rows[-1, -1]
            even[name] = plus["angles"][0] + minus["angles"][0]
            reversed_part[name] = rows[1, -1]["angles"][0] + rows[-1, 1]["angles"][0]
            external[name] = plus["external_square"] + minus["external_square"]
            assert abs(p["mixed"] - even[name] + reversed_part[name]) < 1e-12
            denom = 48 * np.cumsum(v).sum()
            assert denom == scale * {"broad": 288, "fine": 96}.get(name, 144)
            assert 2 * n * 0.000227 / denom < 0.000029
            price = (sum(plus["angles"]) - sum(minus["angles"])) / denom
            assert abs(price - 1 / 108) < 1e-13
        if n == 6:
            assert abs(even["middle"] - even["regrouped"]) < 1e-12
            assert abs(reversed_part["middle"] + 0.09316170) < 1e-8
            assert abs(reversed_part["regrouped"] + 0.23709175) < 1e-8
        np.testing.assert_array_equal(
            waves["fine"], waves["broad"] * (-1) ** np.arange(n - 1)
        )
        assert panels["broad"]["closures"] == panels["fine"]["closures"]
        assert external["broad"] - external["fine"] == (-152 if n == 6 else -528)
        assert abs(even["broad"] - even["fine"] + 0.06025629216) < 1e-11
