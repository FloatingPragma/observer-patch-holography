"""Forward arms on the chart and independent block inversion of the records."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.sparse import csr_matrix

from . import aperture_paths as a

REC = json.loads(a.OUT.read_bytes())


def fractions(rows):
    return np.array([[float(F(x)) for x in row] for row in rows])


def test_replay_and_resolution():
    assert json.loads(json.dumps(a.run())) == REC
    r = REC["trials"]
    for key in r:
        assert not any(map(F, r[key]["readings"][0] + r[key]["readings"][1]))
    for key, coeffs in (
        ("three", [-2, 1, 1, 0, 0]),
        ("one", [0, 0, 0, 1, 0]),
        ("five", [-2, 1, 1, 1, 1]),
    ):
        assert list(map(F, r[key]["inferred"][2])) == [F(k, 243) for k in coeffs]
    assert r["three"]["readings"][2] == ["0", "0", "0", "1/729", "0", "1/243"]
    assert r["one"]["readings"][2] == ["0", "1/243", "0", "1/729", "0", "0"]
    assert r["cut"]["readings"][2][-1] == "1/243"
    assert r["cut"]["predicted_E"][2] == "0"
    assert max(max(row[:-1]) for row in REC["gain_ceiling"]) == 222
    assert max(row[-1] for row in REC["gain_ceiling"]) == 43
    assert 222 * F(2, 10**7) < F(1, 20000) < F(1, 243) / 2
    assert 44 * F(2, 10**7) < F(1, 100000)


def test_chart_and_inverse():
    chart, *_ = a.o.rim.fr.sphere_input.build(False)
    C = csr_matrix(
        np.array([[d.get(i, 0) for d in chart.curl] for i in range(len(chart.seams))])
    )
    lap, area = C.T @ C, np.array(chart.areas, dtype=float)[:, None]
    for key, taps in (
        ("three", a.THREE),
        ("one", a.ONE),
        ("five", a.ALL),
        ("cut", a.THREE),
    ):
        L = lap if key != "cut" else lap - C[888].T @ C[888]
        for y in (-1, 1):
            q = np.zeros((len(area), 4))
            p = np.zeros_like(q)
            q[251] = [0.1, -0.1, 0.1, -0.1]
            p[[236, 232, 252, 256]] = np.array([1, -1, y, -y])[:, None]
            history, readings = [], []
            for t in range(7):
                p -= L @ q / 3
                q += p / (3 * area)
                history.append(p.copy())
                for j, (delay, gain) in taps.items():
                    if t >= delay:
                        q[j, :2] += float(gain) * history[t - delay][j, :2]
                if t == 2 and key == "five":
                    # Background-sensitive squared displacement, disabled arm.
                    h = np.mean(q[236, 2:] - q[232, 2:])
                    assert abs(h - (86 + 2 * y) / 243) < 1e-14
                ports = C @ q
                x, w, v, z, e = [s * ports[k] for k, _, _, s, *_ in REC["ports"]]
                readings.append(np.array([x, w, v, p[251], z, e]) @ [5, -5, -5, 5])
            actual = np.array(readings)[:-1].copy()
            actual[:, 3:5] = np.array(readings)[1:, 3:5]
            expected = fractions(REC["trials"][key]["readings"])
            np.testing.assert_allclose(actual, expected, atol=1e-13, rtol=0)

    kernel = np.array(a.kernels(chart), dtype=float).transpose(1, 2, 0)
    forward = np.zeros((36, 30))
    for n in range(6):
        for h in range(n + 1):
            forward[6 * n : 6 * n + 6, 5 * h : 5 * h + 5] = kernel[n - h]
    mask = np.arange(36) % 6 != 5
    inverse = np.linalg.inv(forward[mask])
    held = forward[~mask] @ inverse
    norms = np.column_stack(
        (abs(inverse).sum(axis=1).reshape(6, 5), abs(held).sum(axis=1))
    )
    ceiling = np.array(REC["gain_ceiling"])
    assert np.max(norms - ceiling) < 1e-10 and np.max(ceiling - norms) < 1
