"""A stationary excitation line in the original charge and occupancy detector."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from ..slice202 import long

BASE = long.HERE
SAMPLES = 1024
STARTS = (0, 6977 - SAMPLES)
PATH = (1, 0, 2)  # H,A,B in path order
BRANCH = (-0.2, 3.6)


def block_meters(h, f, first, g, chi, phase):
    # Empty neighbours. The one lower has the same fields at each possible site.
    fields = np.array([[h + 3, f], [h, f], [h, f + 3]])
    diag = chi * np.sum(fields**2, axis=1)
    visits = []
    for j in (0, 1) if first else (1, 0):
        d = np.eye(3)[j] - np.eye(3)[j + 1]
        visits.append(expm(-1j * (np.diag(diag) + g * np.outer(d, d))))
    a, b = visits
    shift = np.diag([phase, 1, phase])
    return b @ a, b @ shift @ a


def multipliers(u):
    vals, vec = np.linalg.eig(u)
    e = -np.angle(vals)
    e[e < BRANCH[0]] += 2 * np.pi
    assert np.max(e) < BRANCH[1]
    IX = np.argsort(e)
    return e[IX], vec[:, IX]


def line(even, odd, at, merged):
    p, x = multipliers(even)
    q, y = multipliers(odd)
    assert abs(np.linalg.det(odd) / np.linalg.det(even) + 1) < 1e-12
    rates = q[None, :] - p[:, None]
    # X(t) = Re sum C_ab exp(i (q_b - p_a)t) on sharp, left-ordered launch.
    coeff = x[at, :].conj()[:, None] * (x[:2].T @ y[:2].conj()) * y[at, :]
    target = rates[0, 0]
    mask = np.zeros((3, 3), dtype=bool)
    mask[0, 0] = True
    if merged:
        assert abs(rates[2, 2] - target) < 1e-12
        mask[2, 2] = True
    signal = coeff[mask].sum()
    for dist, keep in ((rates - target, ~mask), (rates + target, np.ones_like(mask))):
        assert np.min(abs(np.sin(dist[keep] / 2))) > 0.01
    return p, q, float(target), signal


def detector(x, w, start):
    t = np.arange(start, start + SAMPLES)
    weight = np.sin(np.pi * (t - start) / SAMPLES) ** 2
    return 2 * np.sum(weight * x[t] * np.exp(-1j * w * t)) / weight.sum()


def peaks(x, start):
    window = (
        x[start : start + SAMPLES] * np.sin(np.pi * np.arange(SAMPLES) / SAMPLES) ** 2
    )
    magnitude = 4 * abs(np.fft.rfft(window)) / SAMPLES
    return [
        i
        for i in range(1, len(magnitude) - 1)
        if magnitude[i] > 0.1 and max(magnitude[i - 1], magnitude[i + 1]) < magnitude[i]
    ]


def output(z):
    return [float(z.real), float(z.imag)]


def single_count(s):
    # Hold the lower on the unvisited leaf. The pair compares the outgoing
    # upper position on a sharp launch and on an auxiliary coherent input.
    idle = next(i for i in PATH if i not in s.edges[0])
    x, y = sorted(
        (i for i, w in enumerate(s.words) if w[idle] == 5),
        key=lambda i: PATH.index(s.words[i].index(4)),
    )
    states = np.eye(6)
    ps = []
    for v in (states[x], (states[x] + 1j * states[y]) / np.sqrt(2)):
        w = s.evolve(1, v)
        assert abs(abs(w[x]) ** 2 + abs(w[y]) ** 2 - 1) < 1e-12
        ps.append(float(abs(w[y]) ** 2))
    z = complex(1 - 2 * ps[0], 1 - 2 * ps[1])
    return ps, z


def verify_reduction(s, even, odd):
    # Exact upper-erasure reference propagated as a different inventory.
    labels = {i: 0 if z == 4 else z for i, z in zip(s.owners, s.initial, strict=True)}
    unloaded = Sector(s.edges, labels, s.fluxes[0])
    ix = [next(k for k, w in enumerate(unloaded.words) if w[i] == 5) for i in PATH]

    def sweep(q):
        return expm(-1j * q._generator(q.layers[1])) @ expm(
            -1j * q._generator(q.layers[0])
        )

    assert np.max(abs(sweep(unloaded)[np.ix_(ix, ix)] - even)) < 1e-12
    u = sweep(s)
    for sign, m in ((1, even), (-1, odd)):
        basis = np.zeros((6, 3))
        for j, word in enumerate(s.words):
            w = [word[k] for k in PATH]
            basis[j, w.index(5)] = (1 if w.index(4) < w.index(0) else sign) / np.sqrt(2)
        assert np.max(abs(u @ basis - basis @ m)) < 1e-12


def panel(t, g, chi):
    c, h, first, f = (
        t[k] for k in ("charge_A", "write_AH", "birth_first", "gate_reference")
    )
    lower = int(c == -3)
    h -= 3 * (lower == 0)
    k = 1 if first else -1
    labels = {0: 5 if lower else 4, 1: 4 if lower else 5, 2: 0}
    s = Sector(((0, 1), (0, 2))[::k], labels, (t["write_AH"], f)[::k])
    ps, phase = single_count(s)
    assert abs(phase - np.exp(-2j * g)) < 1e-12
    even, odd = block_meters(h, f, first, g, chi, phase)
    p, q, w, signal = line(even, odd, lower, h == -3 and f == 0)
    verify_reduction(s, even, odd)
    y = long.history(c, t["write_AH"], first, f)
    x = 1 + y[::2, 2] - 2 * y[::2, 3]
    copied = 1 + y[::2, 5] - 2 * y[::2, 6]
    check(y[list(long.STOPS)].tolist(), t["stops"])
    # An added 0.01 per count on the odd order only. Every charge report is
    # unchanged. An added price per upper instead shifts both sectors equally.
    plus = np.eye(3, dtype=complex)[:, lower]
    minus = plus.copy()
    altered = np.empty_like(x)
    for j in range(len(x)):
        charge = (abs(plus[2]) ** 2 + abs(minus[2]) ** 2) / 2
        assert abs(charge - y[2 * j, 2]) < 1e-10
        cross = np.vdot(minus[:2], plus[:2])
        assert abs(cross.real - x[j]) < 1e-10
        altered[j] = (cross * np.exp(0.02j * j)).real
        plus, minus = even @ plus, odd @ minus
    readings = []
    for start in STARTS:
        z = detector(x, w, start)
        mark = detector(copied, w, start)
        shifted = detector(x, w + 0.02, start)
        bins = peaks(x, start)
        assert round(w * SAMPLES / (2 * np.pi)) in bins
        readings.append(
            dict(
                first_sweep=start,
                peak_indices=bins,
                changed_odd_price=output(detector(altered, w, start)),
                detected=output(z),
                marked=output(mark),
                shifted=output(shifted),
                amplitude=float(abs(z)),
                discrepancy=float(abs(z - signal)),
            )
        )
    return dict(
        h=h,
        f=f,
        one_count_right=ps,
        even_phase=p.tolist(),
        odd_phase=q.tolist(),
        gap=w,
        coincident_high=h == -3 and f == 0,
        coefficient=output(signal),
        readings=readings,
    )


def read():
    source = (BASE / "long_13952.json").read_bytes()
    data = json.loads(source)
    manifest = (BASE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == data["manifest_sha256"]
    calibration = (BASE / "intrinsic.json").read_bytes()
    ref = json.loads(calibration)
    panels = {
        key: panel(t, ref["exchange"], ref["electric"])
        for key, t in data["panels"].items()
    }
    n = Counter(p for a in data["examples"] for p in a["panels"])
    assert len(data["examples"]) == 39 and sum(n.values()) == 78
    for key, item in panels.items():
        item["triples"] = n[key]
    return dict(
        run=data["run"],
        release=json.loads(manifest)["release"],
        manifest_sha256=data["manifest_sha256"],
        source_sha256=sha256(source).hexdigest(),
        calibration_sha256=sha256(calibration).hexdigest(),
        sweeps_per_window=SAMPLES,
        panels=panels,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("checks required")
    d = read()
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")
    check(d, json.loads(out.read_bytes()))
    print("Stationary line and occupancy controls verified")
