"""Recover the conserved duration response by stopping at a random local count."""

from hashlib import sha256
from itertools import combinations, permutations
import json
from math import asin, cos, log, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, WORK_PER_PHASE
from ...research.free_records.box import cli
from ..calibration import locality
from ..row_02 import launch_floor
from . import meter, steady

ROOT = Path(__file__).resolve().parents[1]
N = 2**40
SEED = 2026121342
# One yes fraction on each of 36 inputs for each of 12 panels.
EPS = sqrt(log(2 * 36 * 12 / 0.01) / (2 * N)) + 1e-10
PHASE_RADIUS = 1e-10


def differences(angles):
    return [b - a for a, b in combinations(angles, 2)]


def delay(gaps, smooth):
    """Positive coefficients cancelling the requested lines on these guides."""
    w = np.ones(1)
    for theta in gaps:
        w = np.convolve(w, [1.0, -2 * cos(theta), 1.0])
    for _ in range(smooth):
        w = np.convolve(w, [1.0, 1.0])
    if w.min() <= 0:
        raise ValueError("This schedule does not give a positive detector")
    w /= w.sum()
    require = np.polynomial.polynomial.polyval(np.exp(1j * np.asarray(gaps)), w)
    assert abs(require).max() < 2e-12
    return w


def visits(s):
    """Assemble a generator from electric readings and active signed ports."""
    eye = np.eye(len(s.words))
    h = [
        np.diag(s.electric) + RATE * sum(eye - eye[s.swaps[j]] for j in layer)
        for layer in s.layers
    ]
    assert len(h) == 2
    a, b = [expm(-1j * x) for x in h]
    return h, b @ a, (h[0] + a.conj().T @ h[1] @ a) / 2


def work(s, w, v):
    """One mean per delay, from two sets of terminal copies."""
    pair = []
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    for _ in w:
        costs = []
        for layer, gate in zip(s.layers, gates, strict=True):
            # No apparatus operation or mark is carried to the next input.
            r = s.work(v, layer)
            costs.append(r["total"] / WORK_PER_PHASE)
            v = gate @ v
        pair.append(sum(costs) / 2)
    return np.array(pair)


def filtered(s, w):
    h, u, d = visits(s)
    p = np.zeros_like(d)
    z = np.zeros_like(d)
    t = d
    for j, r in enumerate(w):
        p += r * t
        z += sum(w[j + 1 :]) * t
        t = u.conj().T @ t @ u
    assert np.linalg.norm(u.conj().T @ p @ u - p) < 1e-11
    assert np.linalg.norm(d - p - z + u.conj().T @ z @ u) < 1e-11
    return p, u, d


def blind():
    # Draw the sum of ten independent uniform integers 0,...,7. Same for
    # every input, charged background and pair of detector settings.
    return np.polynomial.polynomial.polypow(np.ones(8) / 8, 10)


def tomography(s, rng):
    """Sharp preparations and a real and imaginary superposition per pair."""
    w = blind()
    eye = np.eye(len(s.words))
    scale = max(s.electric) + 2 * RATE
    assert all(len(layer) == 1 for layer in s.layers)
    bank = []

    def measure(v):
        p = float(w @ work(s, w, v) / scale)
        successes = int(rng.binomial(N, round(p, 12)))
        bank.append(successes)
        return scale * successes / N

    n = len(eye)
    a = np.diag([measure(e) for e in eye]).astype(complex)
    for i, j in combinations(range(n), 2):
        mid = (a[i, i] + a[j, j]).real / 2
        x, y = [measure((eye[i] + t * eye[j]) / sqrt(2)) for t in (1, 1j)]
        a[i, j] = complex(x - mid, mid - y)
        a[j, i] = a[i, j].conjugate()
    # Same-parity line suppression is checked on the prior calibration.
    leak = (n - 1) * scale * (0.17**10 + 1e-10)
    radius = (1 + (n - 1) * 2 * sqrt(2)) * scale * EPS + leak
    return bank, a, radius


def log_distance(angles, a, radius):
    """Weyl's inequality, allowing every matching, origin and winding."""
    prices = 2 * np.linalg.eigvalsh(a)
    r = (np.asarray(list(permutations(angles))) - prices) % tau
    r.sort(axis=1)
    gaps = np.diff(np.column_stack((r, r[:, 0] + tau)), axis=1)
    return float((tau - gaps.max()) / 2 - 2 * radius - PHASE_RADIUS - 1e-10)


def closure(s, estimate, radius):
    """Infer sweep multipliers from two separate single-visit moments."""
    h = [s._generator(layer) for layer in s.layers]
    spectra = [np.linalg.eigh(x) for x in h]
    mirror = [
        s.words.index(tuple({0: 4, 4: 0, 5: 5}[v] for v in word)) for word in s.words
    ]
    eye = np.eye(6)
    orig = [i for i, j in enumerate(mirror) if i < j]
    u = np.zeros((6, 6), complex)
    overlap = 1.0
    separation = np.inf
    angles = []
    for sign in (1, -1):
        basis = (eye[:, orig] + sign * eye[:, mirror][:, orig]) / sqrt(2)
        e, v = np.linalg.eigh(basis.T @ estimate @ basis)
        separation = min(separation, np.diff(e).min())
        rays = basis @ v
        moments = []
        for values, probes in spectra:
            probs = abs(probes.conj().T @ rays) ** 2
            moments.append(np.exp(-1j * values) @ probs)
        x, y = moments
        overlap = min(overlap, min(abs(x)), min(abs(y)))
        multipliers = x * y / abs(x * y)
        angles += (-np.angle(multipliers)).tolist()
        u += (rays * multipliers) @ rays.conj().T
    # Each parity block is orthogonal. Projector perturbation from the
    # residual of an estimated eigenvector in its correct block.
    eta = radius / (separation - radius)
    assert separation > 2 * radius and overlap > 2 * eta
    phase_error = 2 * asin(2 * eta / overlap)

    def error(n):
        return float(2 * (3 * eta + n * phase_error) + 1e-9)

    first = np.array([word.index(5) == s.initial.index(5) for word in s.words])
    pred1 = float(np.sum(abs(u[first, 0]) ** 2))
    pred9 = float(abs(np.linalg.matrix_power(u, 9)[0, 0]) ** 2)
    return u, dict(
        least_overlap=float(overlap),
        minimum_spacing=float(separation),
        recovered_angles=angles,
        home=pred1,
        home_radius=error(1),
        sharp_9=pred9,
        sharp_9_radius=error(9),
    )


def release(panel, lines, floor, rng):
    s, _ = launch_floor.setup(panel)
    bank, a, radius = tomography(s, rng)
    closed, report = closure(s, a, radius)
    gaps = sum((differences(lines[k]) for k in ("even_phase", "odd_phase")), [])
    w = delay(gaps, 1)
    p, u, d = filtered(s, w)
    lowpass = np.polynomial.polynomial.polyval(
        np.exp(1j * np.array(gaps)), np.ones(8) / 8
    )
    assert max(abs(lowpass)) + 7 * 2 * PHASE_RADIUS < 0.17
    dist = log_distance(lines["even_phase"] + lines["odd_phase"], a, radius)
    assert dist > 0.1285 and np.linalg.norm(closed - u, 2) < report["home_radius"] / 2
    assert np.linalg.norm(p - a, 2) < radius
    ground = np.linalg.eigvalsh(a)[0]
    excess = 2 * (a[0, 0].real - ground)
    # A separate stop after one sweep. The rival keeps only the conserved
    # duration contribution as a time-independent generator.
    site = s.initial.index(5)
    at = [j for j, r in enumerate(s.words) if r[site] == 5]

    def home(v):
        return float(np.sum(abs(v[at, 0]) ** 2))

    pred = home(expm(-2j * a))
    original = home(u)
    assert abs(original - floor["lower_home"]) < 2 * launch_floor.EPS
    assert abs(pred - floor["lower_home"]) > 4 * radius + 2 * launch_floor.EPS
    minimum = floor["minimum"]
    held = launch_floor.pair.mean(floor["sharp_9"], (1, 0))
    assert abs(held - report["sharp_9"]) <= report["sharp_9_radius"] + launch_floor.EPS
    assert (
        abs(floor["lower_home"] - report["home"])
        <= report["home_radius"] + 2 * launch_floor.EPS
    )
    return dict(
        closure=report,
        held_sharp_9=held,
        any_log_distance_lower=dist,
        weights=w.tolist(),
        yes=bank,
        scale=float(max(s.electric) + 2 * RATE),
        operator_radius=float(radius),
        launch_per_count=float(a[0, 0].real),
        lowest_per_count=float(ground),
        excess_per_sweep=[float(excess - 4 * radius), float(excess + 4 * radius)],
        lift_minimum=minimum,
        below_all_lifts=bool(excess + 4 * radius < minimum[0]),
        home_from_duration_only=pred,
        home_radius=float(4 * radius),
        home_record=floor["lower_home"],
        home_from_visits=original,
        initial_two_mean=float(d[0, 0].real),
        residual_phase_visibility=float(abs(np.trace(expm(2j * p) @ u)) / 6),
    )


def marker(q):
    s, order = steady.arm(q)[0]
    _, u, _ = visits(s)
    gaps = differences(np.angle(np.linalg.eigvals(u)))
    w = delay(gaps, 1)
    p, _, _ = filtered(s, w)
    results = []
    for k in order:
        raw = work(s, w, np.eye(3)[k])
        x = float(w @ raw)
        assert abs(x - p[k, k]) < 1e-12
        results.append(dict(means=raw.tolist(), price=x))
    return dict(weights=w.tolist(), trials=results)


def two_lowers():
    s, idx = locality.sector(False)
    _, u, _ = visits(s)
    gaps = differences(np.angle(np.linalg.eigvals(u)))
    w = delay(gaps, 2)
    p, _, d = filtered(s, w)
    rows = []
    for sign in (1, -1):
        v = (np.eye(6)[idx[1]] + sign * np.eye(6)[idx[4]]) / sqrt(2)
        raw = work(s, w, v)
        t = float(w @ raw)
        assert abs(t - v.conj() @ p @ v) < 2e-12
        rows.append(dict(sign=sign, means=raw.tolist(), price=t))
    assert abs(rows[0]["means"][0] - rows[1]["means"][0]) < 1e-13
    return dict(weights=w.tolist(), trials=rows, lower_positions=[[0, 2], [1, 3]])


def read(mounted=False):
    info = locality.wiring(mounted)
    paths = [
        ROOT / "slice202/long_13952.json",
        ROOT / "rest_reference/beat.json",
        ROOT / "row_02/launch_floor.json",
        ROOT / "rest_reference/energy_index.json",
    ]
    raw = [f.read_bytes() for f in paths]
    source, beat, old, index = map(json.loads, raw)
    hashes = [sha256(r).hexdigest() for r in raw]
    pin = index["manifest_sha256"]
    assert old["input_sha256"] == hashes[:2]
    assert index["files"]["launch_floor.json"] == hashes[2]
    assert (
        source["manifest_sha256"]
        == beat["manifest_sha256"]
        == old["manifest_sha256"]
        == pin
    )
    for path in [ROOT / "slice202/receipts/level202-r13952"] + (
        [launch_floor.guide.MOUNT] if mounted else []
    ):
        assert sha256((path / "manifest.json").read_bytes()).hexdigest() == pin
    rng = np.random.default_rng(SEED)
    rows = {
        k: release(t, beat["panels"][k], old["panels"][k], rng)
        for k, t in sorted(source["panels"].items())
    }
    groups = {
        k: dict(count=v["count"], panels=list(v["panels"]))
        for k, v in index["groups"].items()
        if k.startswith("release/")
    }
    return dict(
        release=info["release"],
        level_1_manifest=info["manifest_sha256"],
        level_202_manifest=pin,
        inputs={p.name: h for p, h in zip(paths, hashes, strict=True)},
        marker_holders=list(meter.ORDER),
        markers={str(q): marker(q) for q in (0, 1, -3)},
        four_holders=list(locality.IDS),
        two_lowers=two_lowers(),
        runs_per_setting=N,
        frequency_radius=EPS,
        seed=SEED,
        groups=groups,
        panels=rows,
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
