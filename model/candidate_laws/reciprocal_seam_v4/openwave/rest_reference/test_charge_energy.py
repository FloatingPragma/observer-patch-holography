"""Independent three-position calibration and a short-horizon obstruction."""

from itertools import combinations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import charge_energy as study

DATA = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())
LINES = json.loads((study.ROOT / "rest_reference/beat.json").read_bytes())["panels"]
PANELS = json.loads((study.ROOT / "slice202/long_13952.json").read_bytes())["panels"]
iv = MPIntervalContext()
iv.dps = 32


def test_replay():
    check(study.read(), DATA)
    for row in DATA["panels"].values():
        population, energy, held = row["gain"]
        assert population < 78 and energy < 118 and held < 3
        assert row["excess_radius"] < 0.00247
        assert 0.469 < row["low_duration_gap"] < 0.497
        assert (
            row["low_duration_gap"] - row["phase_gap_per_sweep"] / 2
            > 0.061 + 2 * row["duration_radius"] + 1e-10
        )
        for trial in row["trials"].values():
            assert abs(trial["predicted_at_5"] - trial["read_at_5"]) < 0.000081


def adjoint(m):
    return np.array([[v.real - iv.j * v.imag for v in r] for r in m.T])


def folded(key, odd):
    """H,A,B. Integer field prices and closed contact exponentials."""
    line = LINES[key]
    h, f, g = line["h"], line["f"], iv.pi / 4
    electric = [
        iv.mpf(t) / 108 for t in ((h + 3) ** 2 + f**2, h**2 + f**2, h**2 + (f + 3) ** 2)
    ]

    def visit(i):
        m = np.diag(electric)
        m[1, 1] += g
        m[i, i] += g
        m[i, 1] = m[1, i] = -g
        m[2 - i, 2 - i] += 2 * g * odd
        gate = np.zeros((3, 3), object)
        d = (electric[i] - electric[1]) / 2
        w = iv.sqrt(g**2 + d**2)
        phase = iv.exp(-iv.j * (electric[1] + d + g))
        sine = iv.j * iv.sin(w) / w
        gate[1, 1] = phase * (iv.cos(w) + d * sine)
        gate[i, i] = phase * (iv.cos(w) - d * sine)
        gate[i, 1] = gate[1, i] = phase * g * sine
        gate[2 - i, 2 - i] = iv.exp(-iv.j * m[2 - i, 2 - i])
        return m, gate

    order = [0, 2] if PANELS[key]["birth_first"] else [2, 0]
    (a, left), (b, right) = map(visit, order)
    cost = (a + adjoint(left) @ b @ left) / 2
    sweep = right @ left
    eye = np.eye(3, dtype=object)
    yes = np.diag([0, 1, 0]).astype(object)
    masks = [yes, cost]
    v = eye
    for n in range(1, 10):
        v = (left if n % 2 else right) @ v
        for q in (yes, eye - yes):
            event = yes @ v @ q
            masks.append(adjoint(event) @ event)
    # beat_test.py brackets each root of the parity cubic within 1e-10.
    angles = line["odd_phase" if odd else "even_phase"]
    roots = [iv.exp(-iv.j * (iv.mpf(x) + iv.mpf(["-1e-10", "1e-10"]))) for x in angles]
    columns = []
    for i, root in enumerate(roots):
        projector = eye
        for j, other in enumerate(roots):
            if i != j:
                projector = projector @ (sweep - eye * other) / (root - other)
        columns.append([sum((z @ projector).diagonal()).real for z in masks])
    return np.array(columns).T


def entry_sum(m):
    return sum(abs(v) for v in m.flat)


def test_resolution_and_limits():
    for key, panel in DATA["panels"].items():
        e, o = folded(key, 0), folded(key, 1)
        rows = np.column_stack((e, o))
        for row, sample in zip(
            rows[[0, 14, 15, 17, 19, 11]], panel["response"], strict=True
        ):
            assert all(
                abs(x - y) < study.ERROR for x, y in zip(row, sample, strict=True)
            )
        prices = rows[1]
        assert all(
            abs(r - z) < panel["duration_radius"]
            for r, z in zip(prices, panel["duration_per_count"], strict=True)
        )
        # Nominal inverse and the three claimed sensitivities. Treat the
        # stored floating-point entries as exact inputs to the interval check.
        x = np.vstack([np.ones(6), panel["response"]])
        m = np.array([[iv.mpf(float(a)) for a in r] for r in x])
        y = np.array([[iv.mpf(float(a)) for a in r] for r in np.linalg.inv(x[:6])])
        assert entry_sum(np.eye(6, dtype=object) - y @ m[:6]) < 1e-12
        p = np.array([iv.mpf(a) for a in panel["duration_per_count"]])
        for coeff, bound in zip(
            (y, (p - p[0]) @ y, m[6] @ y), panel["gain"], strict=True
        ):
            for r in np.atleast_2d(coeff):
                assert entry_sum(r[1:]) < bound + 1e-10
        if key != "panel_06":
            continue
        a, b, c = e[0]
        w = (c - a) / (c - b)
        assert 0 < w < 1
        assert w * e[1, 1] + (1 - w) * e[1, 2] - e[1, 0] > 0.841
        assert e[17, 0] - w * e[17, 1] - (1 - w) * e[17, 2] > 0.343
        for i, j in combinations(range(2, 10), 2):
            # Even grant a separate initial yes count in each parity.
            x = np.array(
                [
                    np.ones(6),
                    rows[0],
                    [*e[0], 0, 0, 0],
                    rows[2 * i + 1],
                    rows[2 * j + 1],
                    prices,
                ],
                dtype=object,
            )
            y = np.linalg.inv(
                np.array(
                    [[float(t.mid) if hasattr(t, "mid") else t for t in r] for r in x]
                )
            )
            y = np.array([[iv.mpf(float(t)) for t in r] for r in y])
            err = entry_sum(np.eye(6, dtype=object) - y @ x)
            assert 2 * (1 - err) > iv.mpf("0.267") * entry_sum(y[:, -1:])
