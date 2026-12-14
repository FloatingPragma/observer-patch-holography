"""Check dependency windows, independent entropy differences and radial controls."""

from fractions import Fraction as F
import json
import numpy as np
from . import third_cut as t

REC = json.loads(t.OUT.read_bytes())
UNIT = REC["unit"]


def test_replay():
    replay = t.read()
    rows = replay.pop("results")
    for k, panel in rows.items():
        for body, wanted in zip(panel, REC["results"][k], strict=True):
            for name in ("gains", "fraction", "from_ends"):
                assert np.max(abs(np.asarray(body.pop(name)) - wanted[name])) <= 5
            assert body == dict(support=wanted["support"])
    v = replay.pop("synthetic")
    for key, value in v.items():
        assert abs(value - REC["synthetic"][key]) <= 5
    assert replay == {k: REC[k] for k in replay}


def test_dependencies_and_held_origins():
    _, samples = t.pc.samples()
    layers = t.pc.b.sr.inputs()[1]
    for name, rows in REC["results"].items():
        x = samples[name]
        for start, row in enumerate(rows):
            cones = [{j} for j in range(5)]
            for n in range(3):
                for i in range((n + start) % 2, 4, 2):
                    cones[i] = cones[i + 1] = cones[i] | cones[i + 1]
                assert row["support"][n] == sorted(cones[2])
            assert row["support"][1] == list(range(start, start + 4))
            z = np.array(row["from_ends"]) / UNIT
            signal = z[:, 0] - z[:, 1]
            assert max(abs(signal[:, 0])) < 1e-10
            assert abs(signal[start, 1] + 0.047678718) < 1e-9
            assert abs(signal[1 - start, 1]) < 1e-10
            assert np.all(signal[:, 2] < -0.01165)

            def h(i, j):
                return t.pc.entropy(t.margin(x, i, j))

            left, right = start, 3 + start
            marginal = t.margin(x, left, right)
            chi4 = np.log(3) + h(1, 3) - t.pc.entropy(marginal)
            cmi = h(0, 3) + h(1, 4) - h(1, 3) - t.pc.entropy(x)
            a, b, c = np.array(row["gains"]) / UNIT
            assert abs(b - chi4) < 1e-10 and abs(c - b - cmi) < 1e-10
            assert abs((b - a) / (c - a) - row["fraction"] / UNIT) < 3e-10
            tol = 42e-6
            assert (
                0.423
                < (b - a - 2 * tol) / (c - a)
                < (b - a + 2 * tol) / (c - a)
                < 0.438
            )
            x = layers[0] @ x @ layers[0].conj().T


def test_held_clock_margin_and_volume():
    r = F(423, 1000)
    assert r * (1 - r) * F(81, 19) > F(104, 100)
    v = {k: n / UNIT for k, n in REC["synthetic"].items()}
    x, y, k, h = [v[key] for key in ("x", "y", "k", "h")]

    def shell(tip):
        # Substitute z=sqrt(1-h/t) or integrate independently on a fixed rule.
        z, w = np.polynomial.legendre.leggauss(32)
        t = x + (tip - x) * (z + 1) / 2
        return w @ (t * t / np.sqrt(1 - h / t)) * (tip - x) / 2

    assert abs(shell(1) - (k**3 - x**3) / 3) < 2e-10
    assert abs(shell(y) - (y**3 - x**3) / 3 - v["middle_volume_gain"]) < 2e-10
    assert v["middle_volume_gain"] > 0.44 * v["lost_outer"]
    rho = (y * y - x * x) / (1 - x * x)
    assert abs(rho - REC["results"]["B"][0]["fraction"] / UNIT) < 1e-9
    for lam in (0, 0.02, 0.08):
        f3, f4, f5 = [1 - h / t - lam * t * t for t in [x, y, 1]]
        assert min(f3, f4, f5) > 0.81
        d = (f4 - (1 - rho) * f3 - rho * f5) / f5
        factor = rho * (1 - rho) * x * (1 + x) * (1 + x + y) / (y * (x + y) * (1 + y))
        assert abs(d - factor * h / f5 * (1 / x - 1) ** 2) < 1e-12
        assert d > 1.04 * max(1 - f3 / f5, 0) ** 2
    assert v["clock4"] - v["linear"] > 0.00882
    assert 1.04 * (1 - v["clock3"]) ** 2 > 0.002
