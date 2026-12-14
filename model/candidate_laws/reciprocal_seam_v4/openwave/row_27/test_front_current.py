"""Direct field and local continuity checks for the three vs six receivers."""

from fractions import Fraction as F
import json
from math import asin
from itertools import product
import numpy as np

from . import front_current as fc
from ..row_26 import cap_mix


def test_replay_and_timing():
    data = json.loads(fc.OUT.read_bytes())
    assert data == json.loads(json.dumps(fc.read()))
    rows = data["rows"]
    assert [r["current_degrees"] for r in rows[:5]] == [60, 30, -30, 0, -60]
    assert len({tuple(r["earlier"]) for r in rows[:5]}) == 5
    assert rows[2]["first_346"] == rows[3]["first_346"] == ["0", "1/729", "0"]
    assert rows[-1]["earlier"] == rows[1]["earlier"]
    assert rows[-1]["electric_degrees"] - rows[-1]["current_degrees"] > 8
    # Worst-case raw errors after the four arms.
    err = 2e-6
    assert err < 5e-5 < 1 / 2916 - err
    for row in rows:
        x = np.array([float(F(a)) for a in row["spokes"]])
        r = abs((x * x) @ np.exp(1j * np.arange(6) * np.pi / 3))
        assert asin((2 * sum(abs(x)) * err + 6 * err**2) / r) < 0.0023


def test_continuity_and_full_echo():
    data = json.loads(fc.OUT.read_bytes())
    src, g, *_ = cap_mix.chart_data()
    assert src == data["source"]
    c, area = g["curl"], g["area"]
    ids = fc.RING
    seams = np.array(data["seam_owner_owner_outward_sign"])
    np.testing.assert_array_equal(c[seams[:, 0], ids], seams[:, 3])
    rng = np.random.default_rng(346)
    for row in data["rows"]:
        weight = np.ones(len(c))
        weight[123] = float(F(row["w"]))
        lap = c.T @ (weight[:, None] * c)
        links = np.diag(np.diag(lap)) - lap

        # Independent one-count flux calibration at the seven faces.
        block = lap[np.ix_([127, *ids], [127, *ids])]
        assert np.array_equal(block[0], [6, -1, -1, -1, -1, -1, -1])
        circulant = (
            6 * np.eye(6)
            - np.roll(np.eye(6), 1, axis=0)
            - np.roll(np.eye(6), -1, axis=0)
        )
        # The changed 40–41 spring also alters the self reading on face 41.
        circulant[ids.index(41), ids.index(41)] += weight[123] - 1
        assert np.array_equal(block[1:, 1:], circulant)

        def energy(q, p):
            dq = q[None, :] - q[:, None]
            return (
                p * (p - lap @ q / 3) / (2 * area) + np.sum(links * dq**2, axis=1) / 4
            )

        # Nontrivial generic data before a flight step. Local energy changes
        # equal the sum of signed currents, with no controller active.
        q, p = rng.normal(size=(2, len(area)))
        p1 = p - lap @ q / 3
        q1 = q + p1 / (3 * area)
        v = p1 / area
        two = q1 + q
        flow = links * (two[None, :] - two[:, None]) * (v[:, None] + v[None, :]) / 12
        np.testing.assert_allclose(
            energy(q1, p1) - energy(q, p), flow.sum(1), atol=1e-12, rtol=0
        )
        assert min(energy(q, p)) >= 0
        for sign, skip in product((-1, 1), (False, True)):
            # Full on/off launch copies, same preparation as the two-pulse sources.
            # On an otherwise identical copy skip the first possible mirror action.
            p = np.tile((c[123] + sign * c[171])[:, None], (1, 4))
            q = np.zeros_like(p)
            q[127] = [0.1, -0.1, 0.1, -0.1]
            contrast = np.array([5, -5, -5, 5])
            port = []
            spoke = []
            for t in range(1, 6):
                p -= lap @ q / 3
                q += p / (3 * area[:, None])
                if not skip or t != 2:
                    q[row["mirror"], :2] += float(F(row["gain"])) * p[row["mirror"], :2]
                port.append(p @ contrast)
                spoke.append((c[seams[:, 0]] @ q @ contrast) * seams[:, 3])
            p = np.array(port)
            first = np.argmax(abs(p) > 5e-5, axis=0)
            assert first[127] == 3 + skip
            before = first[127] - 1
            early = [i for i in fc.PROBES if abs(p[before, i]) > 5e-5]
            assert early == row["earlier"]
            for j in ids:
                assert not np.any(abs(p[:before, j]) > 5e-5)
                assert bool(abs(p[before, j]) > 5e-5) == (j in early)
            want = np.array([float(F(x)) for x in row["spokes"]])
            ratio = spoke[before] @ want / (want @ want)
            assert abs(ratio) > 0.1
            np.testing.assert_allclose(spoke[before], ratio * want, rtol=0, atol=1e-12)
            if not skip:
                np.testing.assert_allclose(spoke[before], want, atol=1e-12, rtol=0)
                np.testing.assert_allclose(
                    p[3, list(fc.echo.PORTS)],
                    [float(F(x)) for x in row["first_346"]],
                    atol=1e-12,
                    rtol=0,
                )
                np.testing.assert_allclose(
                    spoke[before] ** 2 / 4,
                    [float(F(y)) for y in row["incoming"]],
                    atol=1e-12,
                    rtol=0,
                )
