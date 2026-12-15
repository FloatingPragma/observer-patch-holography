"""Calibrate the initial GH frequency from signed CD readings at twelve."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import exchange_form as e

OUT = Path(__file__).with_suffix(".json")
SLOW, FAST = sorted(np.roots([6488, -7440, 945]))
PAIRS = list(combinations(range(3), 2))
SETTINGS = np.eye(3, dtype=complex)
PROBES = np.vstack(
    (
        SETTINGS,
        [
            (SETTINGS[i] + z * SETTINGS[j]) / np.sqrt(2)
            for i, j in PAIRS
            for z in (1, 1j)
        ],
    )
)


def adapter():
    # A fixed contraction, with misses scored as zero. Only three inputs used.
    return (0.7 * np.eye(5) + 0.2j * np.roll(np.eye(5), 1, axis=0))[:, :3]


def scores(p, gain, t, probes):
    k, h = (np.array(x, complex) for x in e.group(12, "CD"))
    launch = probes @ t.T
    return gain * np.einsum("ai,ij,aj->a", launch.conj(), k + p * h, launch).real


def form(readings):
    a = np.diag(readings[:3]).astype(complex)
    for (i, j), (r, c) in zip(
        PAIRS, np.array(readings[3:]).reshape(-1, 2), strict=True
    ):
        q = (a[i, i] + a[j, j]) / 2
        a[i, j] = (r - q) - 1j * (c - q)
        a[j, i] = a[i, j].conjugate()
    return a


def recover(first, second):
    """Infer both initial odd probabilities and three unit launch directions."""
    gains, v = eigh(form(second), form(first))
    if gains[0] <= 0 or gains[2] - gains[0] < 1e-10 * gains[2]:
        raise ValueError("unresolved change")
    if gains[2] - gains[1] < gains[1] - gains[0]:
        gains = gains[::-1]
        v = v[:, ::-1]
    quiet, slow, fast = gains
    ratio = (slow - quiet) / (fast - quiet)
    d = (SLOW - ratio * FAST) / (SLOW * FAST * (1 - ratio))
    final = d + (1 - fast / quiet) * (1 / FAST - d)
    if max(abs(d), abs(final)) > 1 / 6 + 1e-9:
        raise ValueError("outside calibrated interval")
    v *= np.exp(-1j * np.angle(v[np.argmax(abs(v), axis=0), np.arange(3)]))
    return np.array([d, final]) + 1 / 3, gains, (v / np.linalg.norm(v, axis=0)).T


def infer(p0, reference, quiet, fast):
    """Quiet and fast readings only. Predict the third and early comparisons."""
    d0 = p0 - 1 / 3
    change = quiet / reference[0]
    d = d0 + (1 - fast / (reference[2] * change)) * (1 / FAST - d0)
    slow = reference[1] * change * (1 - SLOW * d) / (1 - SLOW * d0)
    p = d + 1 / 3
    s = (p + 1 / 3) / 2
    return dict(
        initial_odd=float(p),
        slow_forecast=float(slow),
        contact_odd=float(s),
        early_gain=float(3 * s / 4),
        matched_frequency=float(1 / 3 + s / 2),
    )


def two_launches(a, d):
    """Calibrated A and D launches. Common positive detection efficiency."""
    ratio = d / a
    return 1 / 3 + (380 - 624 * ratio) / (93 - 30 * ratio)


def report():
    t = adapter()
    first = scores(1 / 6, 0.7, t, PROBES)
    second = scores(1 / 2, 0.9, t, PROBES)
    p, g, v = recover(first, second)
    ref = scores(1 / 6, 0.7, t, v)
    drift = t @ v.T @ np.diag([1, 0.8, 1]) @ np.linalg.inv(v.T)
    assert np.linalg.norm(drift, 2) < 1
    bare = scores(5 / 12, 0.8, np.eye(5), np.eye(5))
    tests = {}
    for name, source, mix in (
        ("central", 1 / 3, t),
        ("held", 5 / 12, t),
        ("slow_loss", 5 / 12, drift),
    ):
        raw = scores(source, 0.8, mix, v)
        tests[name] = dict(
            known_for_check=source,
            readings=raw.tolist(),
            **infer(p[0], ref, raw[0], raw[2]),
        )
    return dict(
        manifest_sha256=e.r.m.reg.DIGEST,
        scope="Simulated CD sum-minus-difference scores on ABC with a fixed launch adapter. Mode order quiet, slow, fast.",
        sharp_held=bare.tolist(),
        calibration=[first.tolist(), second.tolist()],
        probabilities=p.tolist(),
        gains=g.tolist(),
        mode_real=v.real.tolist(),
        mode_imag=v.imag.tolist(),
        baseline=ref.tolist(),
        comparisons=tests,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
