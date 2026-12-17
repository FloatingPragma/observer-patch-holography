"""Alternative sums, independent local readings and constant-curvature controls."""

import json
from math import cosh, log1p, sinh, sqrt

import pytest

from . import forecast as f


def test_local_clocks():
    old = json.loads((f.HERE.parents[2] / "clocks/counts.json").read_text())
    assert old["manifest_sha256"] == f.stream.PIN
    _, p, s = f.populations()
    for i, receiver in enumerate(f.stream.PANEL):
        row = f.PAIRS.index((i, i))
        checks = 0
        for date, counts in old["intervals"][str(receiver)].items():
            n = int(date)
            if n <= f.CAP:
                assert counts == [int(p[row, n]), int(s[row, n])]
                checks += 1
        assert checks >= 10


def test_integer_diamonds():
    result = f.forecast()
    assert json.dumps(result, indent=2) + "\n" == f.OUTPUT.read_text()
    h, _, _ = f.populations()
    for z in result["directions"]:
        i, j = map(f.stream.PANEL.index, (z["receiver"], z["remote"]))
        row = f.PAIRS.index(tuple(sorted((i, j))))
        for k, q in enumerate(f.Q):
            n = z["first_delivery"] + q
            counts = [(n + 1 - a, int(b)) for a, b in enumerate(h[row, : n + 1]) if b]
            assert sum(w * b for w, b in counts) == z["point_cross_local"][k][0]
            assert (
                sum((w * (w - 1) // 2) * b for w, b in counts)
                == z["pair_cross_local"][k][0]
            )
        assert z["small_c_slope_lower_milli"] > z["small_c_slope_upper_milli"]
        assert z["held_cross_max_ceiling"] < 87200000000
        assert z["observed_cross_min_floor"] > 97600000000
        assert z["pairs_K8_max_ceiling"] < 1620
        assert z["pairs_K128_min_floor"] > 1850


def G(z):
    a = (z - 1) / 2
    return log1p(a) - a / (1 + a)


def zeta(v):
    a, b = 1, 2
    while G(b) < v:
        b *= 2
    for _ in range(72):
        m = (a + b) / 2
        if G(m) < v:
            a = m
        else:
            b = m
    return (a + b) / 2


@pytest.mark.parametrize("base,rate", [(1, 0.7), (1.2, 1.1)])
def test_known_geodesic(base, rate):
    # The shape and speed are supplied here. Hold back the final two volumes.
    x = [0.3, 0.65, 1.3, 3.6]
    obs = [(G(base * cosh(t) + rate * sinh(t)), G(cosh(t))) for t in x]
    U, W = [], []
    for remote, local in obs:
        z = zeta(local)
        U.append(sqrt(1 - z**-2))
        W.append(zeta(remote) / z)
    slope = (W[1] - W[0]) / (U[1] - U[0])
    start = W[0] - slope * U[0]
    assert slope == pytest.approx(rate, abs=1e-12)
    assert start == pytest.approx(base, abs=1e-12)
    for k in (2, 3):
        prediction = G((start + slope * U[k]) * zeta(obs[k][1]))
        assert prediction == pytest.approx(obs[k][0], abs=1e-12)
    K = [(sqrt(r) - sqrt(l)) / l**0.25 for r, l in obs]
    assert K[0] > K[1] > K[2] > K[3]


def test_flat_contact():
    for t in [0.3, 0.65, 1.3, 3.6]:
        remote = (t * t + 1.4 * t) ** 2
        local = t**4
        assert (sqrt(remote) - sqrt(local)) / local**0.25 == pytest.approx(1.4)


def test_middle_two_allow_positive_fit():
    # Independent numerical witness to the existence proof in the note.
    for row in f.forecast()["directions"]:
        obs = row["point_cross_local"][1:3]

        def slope(c, x, l):
            v = zeta(c * l)
            return (zeta(c * x) - v) / sqrt(v * v - 1)

        a, b = float(f.PIVOT), 2e-8

        def difference(c, obs=obs):
            return slope(c, *obs[0]) - slope(c, *obs[1])

        assert difference(a) > 0 > difference(b)
        for _ in range(65):
            m = (a + b) / 2
            if difference(m) > 0:
                a = m
            else:
                b = m
        assert abs(difference(a)) < 1e-5
