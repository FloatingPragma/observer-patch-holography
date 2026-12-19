"""Independent link updates, moving ticks and likelihood on the phase deliveries."""

from itertools import product
import json
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import G
from ...unison_weave.law import PLUS, TEST, setup
from . import audit, phase, rate, settle


POINTS = np.array(
    [(1, 1), (0, 0), (2, 2), (np.sqrt(0.75), 1), (0.737, 1.073), (1.2, -0.29)]
)
GENERATOR = -1j * (pi / 6) * G


def _electrical(info, tape, mesh, words):
    """Compute the cumulative response from changes at each home alone."""
    n = len(info["faces"])
    lap = 3 * np.eye(n)
    lap[np.arange(n)[:, None], info["neighbors"]] = -1
    source = words[:, :, -1] // 3 % 3 - words[:, :1, 0] // 27
    assert not source.sum(0).any()
    potential = np.linalg.solve(lap + 1 / n, source)
    low, high = mesh.ends.T
    field = (potential[low] - potential[high]).T
    # Static edge offsets are independent per start. The component of y
    # orthogonal to x cancels identically in the ratio of Gaussian densities.
    x = field[:-1] - field[:-1].mean(0)
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    y -= y.mean(0)
    costs = np.array([np.sum((y - g * x) ** 2) / 6 for g in POINTS[:, 1]])
    return field, costs - costs[0], np.sum(x * x) / 3, np.sum(x * y) / 3


def _direct(info, tape, rows):
    """Propagate the actual matrices separately for each rate pair, plus tangents."""
    mesh = connection.Mesh(info)
    axes = setup(info)[-1]
    words = sphere._codes(info).astype(int).reshape(len(info["faces"]), -1, 3)
    field, cost, precision, rhs = _electrical(info, tape, mesh, words)
    gradient = np.diff(field, axis=0, prepend=np.zeros_like(field[:1]))
    ticks = np.stack([expm(s * GENERATOR) for s in POINTS[:, 0]])
    normal = expm(GENERATOR)
    clocks = np.zeros((len(rows), len(POINTS), 5, 3), complex)
    clocks[:, :, :, 0] = PLUS
    locations = [r["origin"] for r in rows]
    moves = np.zeros(len(rows), int)
    results = np.full((len(rows), len(POINTS), 3), np.nan)
    drift = np.zeros(len(mesh.ends))
    for t in range(max(r["t"] for r in rows)):
        paths, _, gain = audit._paths(mesh.ends, tape["lab"][t], words[:, t])
        theta = (tape["lo"][t] - tape["hi"][t]) / np.sqrt(12)
        z = np.expm1(1j * theta[:, None, None])
        pulse = np.eye(5) + z * ports.P[axes] + z.conj() * ports.Q[axes]
        if t == 0:
            links = np.repeat(pulse[None], len(POINTS), axis=0)
            electric = np.zeros_like(links)
        for k, r in enumerate(rows):
            if t >= r["t"]:
                continue
            calls, locations[k], live = paths[locations[k]]
            assert live == (t + 1 < r["t"])
            moving = any(single and swap for _, _, _, single, swap in calls)
            v = (ticks if moving else normal) @ clocks[k]
            if moving:
                moves[k] += 1
                v[:, :, 1] += v[:, :, 0] @ GENERATOR.T
            for edge, i, j, _, swap in calls:
                gate = pulse[edge]
                v = (gate if i < j else gate.conj().T) @ v
                if swap:
                    # Neutral tails still receive transport. Its derivative
                    # follows from centrality, independently of the amplitude sum.
                    u = links[:, edge]
                    v = (u if i < j else connection.adj(u)) @ v
                    scale = drift[edge] if i < j else -drift[edge]
                    v[:, :, 2] += scale * (v[:, :, 0] @ connection.Y.T)
            clocks[k] = v
            if not live:
                assert locations[k] == r["j"]
                a = TEST[locations[k] % 2].conj() @ v
                y = r["sign"]
                p = abs(a[:, 0]) ** 2
                results[k, :, 0] = p if y > 0 else 1 - p
                results[k, :, 1:] = 2 * y * (a[:, :1].conj() * a[:, 1:]).real
        for h, g in enumerate(POINTS[:, 1]):
            impulse = gain + (g - 1) * gradient[t]
            links[h], electric[h] = mesh.step(links[h], electric[h], impulse)
        drift += field[t] / 3
    assert np.isfinite(results).all()
    return moves, results, cost, precision, rhs


@pytest.mark.parametrize("level", ["L3", "L2"])
def test_joint_direct(level):
    reports = json.loads((settle.HERE / "phase.json").read_bytes())["reports"]
    model = rate.build(level)
    p, (ds, dg) = model.chance(POINTS)
    predictions = np.stack([p, ds, dg], axis=-1)
    meter = np.zeros(len(POINTS))
    precision = rhs = 0.0
    trials = []
    index = 0
    for name, rows in reports.items():
        if not name.startswith(level):
            continue
        info, tape, signs = settle.read(name, phase.ROOT, True)
        moves, direct, cost, power, fit = _direct(info, tape, rows)
        sl = slice(index, index + len(rows))
        recorded = [signs[r["t"] - 1, r["j"]] for r in rows]
        np.testing.assert_array_equal(recorded, [r["sign"] for r in rows])
        np.testing.assert_array_equal(model.y[sl, 0], recorded)
        np.testing.assert_array_equal(model.m[sl], moves)
        np.testing.assert_allclose(predictions[sl], direct, atol=1e-8, rtol=0)
        meter += cost
        precision += power
        rhs += fit
        trials.append(direct[:, :, 0])
        index += len(rows)
    assert index == len(model.m) == {"L3": 127, "L2": 217}[level]
    assert model.precision == pytest.approx(precision, abs=1e-8)
    assert model.gain == pytest.approx(rhs / precision, abs=1e-10)
    prob = np.vstack(trials)
    total = meter + np.log((prob[:, :1] - 1e-7) / (prob + 1e-7)).sum(0)
    np.testing.assert_allclose(model.bounds(POINTS, 0)[0], total, atol=1e-7, rtol=0)
    # Outside the initial interval, even assigning probability one to every
    # observed sign cannot make the joint likelihood reach the threshold.
    best = np.log((prob[:, 0] - 1e-7) / (1 + 1e-7)).sum()
    assert best + precision * (model.radius**2 - (1 - model.gain) ** 2) / 2 > rate.LIMIT
    assert 0 < model.gain - model.radius and model.gain + model.radius < 2
    report = json.loads((settle.HERE / "rate.json").read_bytes())
    panel = report["panels"][level]
    assert report["limit"] == rate.LIMIT == pytest.approx(np.log(200))
    assert panel["half_at_unit"] == pytest.approx(total[3], abs=1e-7)
    box = model.enclosure(limit=rate.LIMIT)[0]
    fixed = model.enclosure(fixed=True, limit=rate.LIMIT)[0]
    np.testing.assert_array_equal(box, [panel["moving"], panel["response"]])
    np.testing.assert_array_equal(fixed, [panel["fixed"], [1, 1]])
    for radius in (0.24, 0.02, 0.0005):
        lower = model.bounds(POINTS, radius)[1]
        for direction in product((-1, 0, 1), repeat=2):
            trial = POINTS + radius * np.array(direction)
            assert np.all(model.bounds(trial, 0)[0] >= lower - 1e-10)


def test_aliases_with_shifted_meter():
    # Adversarial two-component clock. Nine separated maxima with g=1.
    m = 20
    frequency = m * pi * (3 + np.sqrt(5)) / 12
    a = np.zeros(m + 1, complex)
    a[0] = 0.5
    model = rate.Joint([(a, 0.5 * np.exp(1j * frequency), 6, 1)] * 40, [(1.06, 0.02)])
    limits, _ = model.enclosure(limit=rate.LIMIT)
    fixed, _ = model.enclosure(fixed=True, limit=rate.LIMIT)
    for gain in (1, 1.06):
        s = 1 + (2 * pi * np.arange(-4, 5) - 6 * (gain - 1)) / frequency
        peaks = np.column_stack([s, np.full_like(s, gain)])
        np.testing.assert_allclose(model.chance(peaks)[0], 1, atol=1e-12, rtol=0)
        assert np.all(model.bounds(peaks, 0)[0] < rate.LIMIT)
        assert np.all((limits[:, 0] <= peaks) & (peaks <= limits[:, 1]))
        if gain == 1:
            assert np.all((fixed[:, 0] <= peaks) & (peaks <= fixed[:, 1]))
