"""Independent direct clocks on settled routes and continuous enclosure controls."""

import json
from itertools import product
from math import acos, exp, pi

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.optimize import brentq

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import G, RATIO
from ...unison_weave.law import PLUS, TEST, setup
from . import forecast, observe, prepare, rates


POINTS = [
    (0.0, 0.0),
    (0.0, 2.0),
    (2.0, 0.0),
    (2.0, 2.0),
    (1.0, 1.0),
    (1.0, 0.0),
    (0.0, 1.0),
    (0.131, 1.337),
    (1.991, 0.512),
    (0.845, 1.045),
    (0.99, 0.097),
]
GENERATOR = -1j * (pi / 6) * G


def _check_gates(info, tape, rows):
    """Reconstruct the gates in each write on a second delivery, with no rate labels."""
    mesh = connection.Mesh(info)
    low, high = mesh.ends.T
    axes = setup(info)[-1]
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3).astype(int)
    outputs = [[] for row in rows]
    for t in range(1, max(r["t"] for r in rows) + 1):
        lab = tape["lab"][t - 1]
        slot = (lab[high] == low[:, None]).argmax(axis=1)
        high_word = words[high, t - 1, slot]
        gain = high_word // 27 - high_word // 3 % 3
        theta = np.sqrt(connection.S) * (tape["lo"][t - 1] - tape["hi"][t - 1]) / 2
        if t == 1:
            c = np.expm1(1j * theta)[:, None, None]
            link = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
            electric = np.zeros_like(link)
        for row, out in zip(rows, outputs, strict=True):
            if t > row["t"]:
                continue
            path = np.eye(5, dtype=complex)
            swaps = 0
            for stamp, e, i, j, k, _, code, _ in row["events"]:
                if stamp != t:
                    continue
                assert words[i, t - 1, k] == code and lab[i, k] == j
                direction = 1 if i < j else -1
                path = ports.pulse(axes[e], direction * theta[e]) @ path
                if (code // 27 + code // 9 % 3) % 2 and gain[e]:
                    path = (link[e] if i < j else link[e].conj().T) @ path
                    swaps += 1
            assert swaps == int(row["closes"][t - 1] != row["closes"][t])
            out.append((path, swaps))
        if t < max(r["t"] for r in rows):
            link, electric = mesh.step(link, electric, gain)
    return outputs


def _direct(steps, detector, turns):
    """Derive dwell from second arrival and third move. Differentiate gate products."""
    crossings = [t for t, (_, move) in enumerate(steps) if move]
    assert len(crossings) == 4
    _, arrive, leave, _ = crossings
    v = PLUS
    jac = np.zeros((5, 2), complex)
    for t, (gate, move) in enumerate(steps):
        kind = 0 if move else 1 if arrive < t < leave else 2
        tick = turns[kind]
        v = tick @ v
        jac = tick @ jac
        if kind != 2:
            jac[:, kind] += GENERATOR @ v
        v = gate @ v
        jac = gate @ jac
    a = detector.conj() @ v
    return abs(a) ** 2, 2 * (a.conjugate() * (detector.conj() @ jac)).real


@pytest.mark.parametrize("seed", [prepare.FIRST, prepare.STARTS[-1]])
def test_rates_direct(seed):
    first, second = prepare.read(seed)[:2]
    rows = observe.routes(first[0], first[1]["lab"])
    gates = forecast.transforms(first[0], first[1], rows)
    direct = _check_gates(second[0], second[1], rows)
    terms, holds = zip(
        *(
            rates.polynomial(seq, row["j"])
            for seq, row in zip(gates, rows, strict=True)
        ),
        strict=True,
    )
    assert list(holds) == [r["send"] - r["arrival"] - 1 for r in rows]
    p, (ds, dh) = rates.probabilities(np.stack(terms), POINTS)
    for j, (s, h) in enumerate(POINTS):
        turns = [expm(x * GENERATOR) for x in [s, h, 1.0]]
        for i, (row, steps) in enumerate(zip(rows, direct, strict=True)):
            val, gradient = _direct(steps, TEST[row["j"] % 2], turns)
            assert p[i, j] == pytest.approx(val, abs=2e-10)
            np.testing.assert_allclose(
                [ds[i, j], dh[i, j]], gradient, atol=2e-9, rtol=0
            )
    test = rates.Comparison(np.stack(terms), np.array(holds), np.array([1, -1] * 4))
    for r in [0.5, 0.03, 0.002, 0.0005]:
        centers = np.clip(np.array(POINTS), r, 2 - r)
        value, lower = test.bounds(centers, r)
        assert np.all(value >= lower)
        for direction in product([-1, 0, 1], repeat=2):
            trial = centers + r * np.array(direction)
            score = test.bounds(trial, 0)[0]
            assert np.all(score >= lower - 1e-11)
            # Check the individual unitarity remainder before the log tangent bound.
            q, dq = test.chance(centers)
            shifted = test.chance(trial)[0]
            tangent = q + r * (direction[0] * dq[0] + direction[1] * dq[1])
            cap = 2 * (pi / 6 * RATIO * (4 + np.array(holds)) / 2) ** 2 * r * r
            assert np.all(abs(shifted - tangent) <= cap[:, None] + 1e-12)


def test_rate_partition():
    eye = np.eye(5)
    seq = [(name, eye, None) for name in ["free", "cross"] * 4 + ["idle", "free"]]
    assert rates.timed(seq) == ["move", None] * 4 + ["idle", "free"]
    for extra in ("cross", "idle"):
        changed = seq.copy()
        changed.insert(1, (extra, eye, None))
        with pytest.raises(ValueError):
            rates.timed(changed)


def test_reference_dwell_on_all_releases():
    """Reproduce the fixed-h scores without polynomial coefficients or forecast."""
    report = json.loads((prepare.HERE / "rates.json").read_bytes())
    paths, detectors, signs = [], [], []
    reference = expm(GENERATOR)
    for seed in prepare.STARTS:
        info, tape, reads, _ = prepare.read(seed)[1]
        rows = observe.routes(info, tape["lab"])
        for row, steps in zip(rows, _check_gates(info, tape, rows), strict=True):
            # All stationary writes retain the nominal tick. Collapse each
            # maximal fixed product between the four moving ticks.
            blocks = [np.eye(5)]
            for gate, move in steps:
                if move:
                    blocks.append(gate)
                else:
                    blocks[-1] = gate @ reference @ blocks[-1]
            assert len(blocks) == 5
            paths.append(blocks)
            detectors.append(TEST[row["j"] % 2])
            signs.append(reads[row["t"] - 1, row["j"]])

    fixed = np.stack(paths)
    y = np.array(signs)
    assert len(signs) == report["n"] == 1024 and np.isin(y, [-1, 1]).all()

    def chance(s):
        v = fixed[:, 0] @ PLUS
        tick = expm(s * GENERATOR)
        for k in range(1, 5):
            v = np.einsum("bij,bj->bi", fixed[:, k], v @ tick.T)
        p = abs(np.einsum("bi,bi->b", np.conj(detectors), v)) ** 2
        return np.where(y > 0, p, 1 - p)

    numerator = np.log(chance(1) - 1e-7).sum()

    def score(s):
        return numerator - np.log(chance(s) + 1e-7).sum()

    for pair in report["comparisons"]:
        s, h = pair["rates"]
        if h == 1:
            assert score(s) == pytest.approx(pair["log"], abs=1e-8)

    # Two boundary witnesses. Additional aliases require the continuous bound.
    for a, b in [(0, 1), (1, 2)]:
        root = brentq(lambda s: score(s) - np.log(100), a, b)
        assert report["moving"][0] <= root <= report["moving"][1]
        low, high = report["fixed_dwell"]["moving"]
        assert low <= root <= high and min(root - low, high - root) < 0.005
    assert report["fixed_dwell"]["leg_limit"] < 1


@pytest.mark.parametrize("peak", [(1, 1), (1.2, 0.85)])
def test_exact_synthetic_rectangle(peak):
    # n positive readings per direction, p=cos²(k W (s-peak)/2), similarly for h.
    # Each projection is largest with the other rate at its peak.
    n = 16
    coeff = np.zeros((2 * n, len(rates.INDEX)), complex)
    coeff[:, 0] = 0.5
    coeff[:n, 4 * 6] = 0.5 * np.exp(4j * pi / 6 * peak[0])
    coeff[n:, 5] = 0.5 * np.exp(5j * pi / 6 * peak[1])
    test = rates.Comparison(coeff, np.full(2 * n, 5), np.ones(2 * n))
    box, _ = test.enclosure()
    ref = np.cos((1 - np.array(peak)) * np.array([4, 5]) * pi / 12) ** 2
    scale = np.prod(ref - rates.PAD) / (1 + rates.PAD)
    floor = scale * exp(-rates.LIMIT / n) - rates.PAD
    for k, x, fitted in zip((4, 5), peak, box, strict=True):
        width = 2 * acos(np.sqrt(floor)) / (k * pi / 6)
        assert 0 < x - width < x + width < 2
        assert fitted[0] <= x - width and fitted[1] >= x + width
        assert x - width - fitted[0] < 0.03 and fitted[1] - x - width < 0.03


def test_keep_aliases():
    # A two-component clock with a second peak inside the square.
    c = np.zeros((8, len(rates.INDEX)), complex)
    c[:, 0] = 0.5
    c[:, -1] = 0.5 * np.exp(9j * RATIO * pi / 6)
    test = rates.Comparison(c, np.full(len(c), 5), np.ones(len(c)))
    box, _ = test.enclosure()
    for turns in (-1, 0, 1):
        u = 1 + turns * 12 / (9 * RATIO)
        assert test.chance([[u, u]])[0][:, 0] == pytest.approx(np.ones(len(c)))
        assert np.all((box[:, 0] <= u) & (u <= box[:, 1]))
