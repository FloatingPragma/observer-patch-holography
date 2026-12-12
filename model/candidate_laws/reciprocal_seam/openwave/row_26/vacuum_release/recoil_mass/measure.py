"""One phase kick, two reported heights and an unseen release on Level 4."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import factorial, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ....receipts import matches
from ..band_drift.band import develop, cold, ELL, TAGS
from ..band_drift.measure import clean
from ..band_drift.static import BALANCE
from ..sphere import SEED, Survey, Vacuum
from ..boundary import KAPPA, HEIGHT

HERE = Path(__file__).resolve().parent
THETA = pi / 3
HELD = pi / 12
N = 2**32
TAU = 1 / 512
COPIES = 2**48
R = 8 * HEIGHT
EPS = sqrt(log(2 * 128 / 0.01) / (2 * N))
# One trial is the average height, in [0,48*ELL]. The two signs
# have separate banks. Divide their difference by 2*TAU.
READ = 48 * ELL / TAU * sqrt(log(2 * 128 / 0.01) / (2 * COPIES))
TAYLOR = R * 27 * TAU**2 / 6
OMIT = (1.5 * TAU) ** 4 / factorial(4)
BIAS = R * (2 * OMIT + OMIT**2) / TAU


def infer(counts):
    """Receive only the two four-bin banks and common ruler and pulse calibrations."""
    x = np.array(counts) / N
    assert x.shape == (2, 4) and np.all(x.sum(axis=1) == 1)
    # Bins are short high, short low, long high, long low.
    difference = (x[0] - x[1]).reshape((2, 2)) @ np.array([1, -1])
    w = 3 * difference / (4 * sin(THETA))
    err = 3 * EPS / sin(THETA)

    def limits(f):
        return [f @ (w - err), f @ (w + err)]

    lo, hi = limits(ELL**2 * np.array([1, 4]))
    short, long = w
    return dict(
        harmonics=[short, long],
        mobility=[lo, hi],
        mass=[1 / hi, 1 / lo] if lo > 0 else None,
        velocity=limits(ELL * np.array([sin(HELD), 2 * sin(2 * HELD)])),
    )


def endpoint_law(s, vac, pos, y, psi, q, dephased=False):
    """Direct half-swap of each matching. Sum both output intensities."""
    seen = [set() for _ in range(3)]
    probabilities = np.zeros((2, 2, 2))
    for u, v in s.full.seams:
        if not (psi[u] or psi[v]):
            continue
        if y[u] > y[v]:
            u, v = v, u
        jump = round((y[v] - y[u]) / ELL)
        direction = int(round((pos[v, 0] - pos[u, 0]) * 2)) + 1
        assert jump == (2 if direction == 1 else 1)
        assert not seen[direction].intersection((u, v))
        seen[direction].update((u, v))
        d = vac.kick(u, v)
        F = 0 if dephased else np.exp(-q * q * (d @ d) / (4 * KAPPA))
        for j, sign in enumerate((1, -1)):
            a, b = psi[u], psi[v] * np.exp(1j * sign * THETA * jump)
            overlap = np.array([[1, F], [F, 1]])
            for k, amps in enumerate(([1j * a, b], [a, 1j * b])):
                probabilities[j, jump - 1, k] += np.vdot(amps, overlap @ amps).real / 6
    for group in seen:
        assert set(np.flatnonzero(psi)) <= group
    assert np.allclose(probabilities.sum(axis=(1, 2)), 1)
    return probabilities.reshape((2, 4))


def paths(s, vac, y, psi):
    """All positions and electric histories through three exchanges."""
    leaves = defaultdict(list)

    def visit(i, path, z):
        leaves[i].append((z, path))
        if len(path) == 3:
            return
        assert not set(s.g[i]).intersection(BALANCE)
        for j in s.g[i]:
            visit(j, path + [(i, j)], z * 0.5j * TAU / (len(path) + 1))

    for i in np.flatnonzero(psi):
        pair = psi[i] * np.exp(1j * np.array([1, -1]) * HELD * (y[i] - R) / ELL)
        visit(i, [], pair)
    hist = {q: np.zeros((2, 49)) for q in (1, -3, 0)}
    for i, branches in leaves.items():
        z = np.asarray([b[0] for b in branches])
        d = np.zeros((len(branches), vac.modes.shape[1]))
        for j, (_, path) in enumerate(branches):
            for u, v in path:
                d[j] += vac.kick(u, v)
        g = d @ d.T
        costs = np.diag(g)[:, None] + np.diag(g)[None, :] - 2 * g
        for q, bank in hist.items():
            e = np.exp(-q * q * costs / (4 * KAPPA))
            p = np.sum(z.conj() * (e @ z), axis=0)
            assert max(abs(p.imag)) < 1e-12 and min(p.real) > -1e-16
            bank[:, round(y[i] / ELL)] += np.maximum(0, p.real)
    for bank in hist.values():
        total = bank.sum(axis=1)
        assert max(abs(total - 1)) < 2.1 * OMIT
        bank /= total[:, None]
    return hist


def run():
    raw = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    m = json.loads(raw)
    prior = (HERE.parent / "band_drift/readings.json").read_bytes()
    ref = json.loads(prior)
    assert m["release"] == ref["release"] == "20261203-electric-seams-v1"
    assert sha256(raw).hexdigest() == ref["manifest_sha256"]
    entry = next(z for z in m["runs"] if z["seed"] == SEED and z["level"] == 4)
    assert entry["archive_sha256"] == ref["archive_sha256"]
    s = Survey(4)
    assert 21 in s.faces[228] and s.tri[21] == (0, 8)
    pos, y = develop(s)
    assert max(abs(y - R)) <= R
    vac = Vacuum(s.full)
    rng = np.random.default_rng(20261212)
    rows = []
    for w in (2.25, 5.25):
        psi = cold(pos, 0, R, w)
        held = paths(s, vac, y, psi)
        baseline = next(
            r for r in ref["packets"] if r["face"] == 21 and r["width"] == w
        )
        for name, q, load in TAGS:
            p = endpoint_law(s, vac, pos, y, psi, q)
            counts = [rng.multinomial(N, x).tolist() for x in p]
            reading = infer(counts)
            lo, hi = reading["mobility"]
            previous = baseline["signals"][str(q)]["radial_mobility"]
            assert lo < previous < hi
            centers = ELL * (np.arange(49) - 24)
            hist = held[q]
            exact = (hist[0] - hist[1]) @ centers / (2 * TAU)
            events = np.array([rng.multinomial(COPIES, x) for x in hist])
            signed = (events[0] - events[1]).tolist()
            observed = np.array(signed) @ centers / (2 * TAU * COPIES)
            a, b = reading["velocity"]
            assert abs(observed - exact) < READ
            radius = READ + TAYLOR + 2 * BIAS
            assert a - radius < observed < b + radius
            rows.append(
                dict(
                    width=w,
                    tag=name,
                    q=q,
                    diagonal=1.5 + 24 * load**2,
                    counts=counts,
                    recovered=reading,
                    previous_phase_mobility=previous,
                    held_signed_bins=signed,
                    held_mean=exact,
                    held_observed=observed,
                )
            )
    p = endpoint_law(s, vac, pos, y, psi, -3, True)
    counts = [rng.multinomial(N, x).tolist() for x in p]
    blank = infer(counts)
    assert blank["mass"] is None
    return clean(
        dict(
            release=m["release"],
            manifest_sha256=sha256(raw).hexdigest(),
            archive_sha256=entry["archive_sha256"],
            calibration_sha256=sha256(prior).hexdigest(),
            level=4,
            observer=228,
            face=21,
            seed=20261212,
            per_sign=N,
            held_per_sign=COPIES,
            ell=ELL,
            training=THETA,
            held=HELD,
            exposure=TAU,
            errors=dict(
                counter=EPS, held_sampling=READ, taylor=TAYLOR, truncation=2 * BIAS
            ),
            rows=rows,
            dephased=dict(counts=counts, recovered=blank),
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = run()
    if args.verify:
        assert matches(HERE / "readings.json", result)
        print("Verified calibrated recoil and held free motion.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
