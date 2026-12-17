"""Measure an unsigned waiting law at D and compare it with the sealed source banks."""

import argparse
from hashlib import sha256
import json
from math import asin, log, sinh, sqrt
from pathlib import Path

import numpy as np

from . import contacts

OUTPUT = contacts.HERE / "spectrum.json"
SOURCE = contacts.HERE.parents[1] / "clockmatch" / "receipt.json"
SOURCE_HASH = "6ded79815c7a04581db83f0b62f5e0a624a522e9969591297f52f54fc0bb9ba6"
PAIRS = ((0, 0), (0, 1), (1, 1), (1, 2), (4, 5))
N = 2**48
SEED = 202612171813
STEP = log(2)/4
LAST = 128
ERROR = sqrt(32/(2*N)) + 1e-11


def literal(rng, chance):
    """First setting, five quarter services. Run every comparison up to its first success."""
    size = 2**15

    def quiet(n):
        # One whole fair service, then a quarter thinning of an independent record clock.
        yes = rng.integers(2, size=n) == 1
        left = rng.geometric(0.5, n) - 1
        top = np.zeros(n)
        while left.max() > 0:
            live = left > 0
            rank = rng.random(n)
            yes &= ~(live & (rank > top) & (rng.integers(4, size=n) == 0))
            top = np.maximum(rank, top)
            left -= 1
        return yes

    def local(n):
        # Before the first D return take two fair steps per miss. Any return to zero vetoes.
        misses = rng.geometric(chance, n) - 1
        walk = np.zeros(n, dtype=int)
        passed = np.ones(n, dtype=bool)
        for k in range(misses.max()):
            walk += rng.integers(2, size=n) + rng.integers(2, size=n) - 1
            passed &= (walk != 0) | (misses <= k)
        return passed

    entered = int(quiet(size).sum())
    n, trials = entered, 0
    hits = [0, 0, 0]
    while n:
        trials += n
        cross, one, two = rng.multinomial(n, [0.5, 0.25, 0.25]).tolist()
        hits[0] += int(((rng.random(cross) < chance) & quiet(cross)).sum()) if cross else 0
        hits[1] += int((local(one) & local(one)).sum()) if one else 0
        hits[2] += int((local(two) & local(two) & quiet(two) & quiet(two)).sum()) if two else 0
        n = entered - sum(hits)
    return dict(attempts=size, entered=entered, trials=trials, endings=hits)


def experiment(root=None):
    weights = contacts.mixtures()
    returns = weights @ contacts.registered().mean(axis=2) @ weights.T
    if root is not None:
        returns = contacts.collider(root)[1]
    rng = np.random.default_rng(SEED)

    def sample(p):
        return int(rng.binomial(N, round(float(p), 13)))

    bank = []
    for m in range(LAST+1):
        q = 2**(-m/4)
        counts = [sample(q)]
        for i, j in PAIRS:
            local = sqrt(returns[i, i]*returns[j, j])
            one = (2*q*returns[i, j] + local)/4
            counts.append(sample(one + q*q*local/4))
            if i == j == 0:
                counts.append(sample(one))
        bank.append(counts)
    return dict(manifest=contacts.reference.SHA, seed=SEED, trials=N, counts=bank,
                literal=literal(rng, round(float(returns[0, 0]), 13)))


def transform(record):
    """Trapezoid estimates and simultaneous absolute spectral errors for |frequency| <= 2."""
    counts = np.asarray(record["counts"])
    if record["trials"] != N or counts.shape != (LAST+1, 2 + len(PAIRS)):
        raise ValueError("Check spectral design")
    q, hits = counts[:, :1]/N, counts[:, 1:]/N
    if np.min(hits) <= ERROR or np.min(q) < 0 or np.max(q) > 1:
        raise ValueError("Unresolved frequency")
    values = q/(16*hits)
    radius = ERROR*(1/16 + values)/(hits - ERROR)
    weights = np.full((len(q), 1), 2*STEP)
    weights[0] = STEP
    # The second column is the omitted-branch control. It has no analytic tail guarantee.
    errors = (weights*radius).sum(axis=0) + 1e-8
    weighted = weights*values
    mass = weighted.sum(axis=0)
    if np.min(mass-errors) <= 0:
        raise ValueError("Unresolved normalization")

    def interval(f):
        if not 0 <= f <= 2:
            raise ValueError("Outside checked spectral band")
        raw = np.cos(f * STEP * np.arange(len(q))) @ weighted
        mid = raw / mass
        err = errors*(1 + abs(mid))/(mass - errors)
        return mid[:, None] + err[:, None] * [-1, 0, 1]

    return interval


def source():
    """Only recorded sharp populations, and two pairs of terminal quadratures per bank."""
    data = SOURCE.read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != SOURCE_HASH:
        raise ValueError("Check independent source receipt")
    raw = json.loads(data)
    if raw["manifest"] != contacts.reference.SHA:
        raise ValueError("Different World opening")
    record = raw["cells"]["centre"]
    size = raw["per_bank"]
    eps = sqrt(32/(2*size))
    counts = np.asarray(record["sharp_weights_by_bank"])
    blank = counts[:, 2]/size
    active = counts[:, :2].sum(axis=1)/size
    # Both active alternatives have equal weights by the tested bank isometries.
    offsets = eps*np.array([-1, 0, 1])
    gap = np.log(2*(blank[:, None]+offsets)/(active[:, None]-offsets))
    angles = []
    widths = []
    for stop in ("open", "both"):
        tape = np.asarray(record["stops"][stop]["Z_then_rotated_counts"])
        x, y = (tape[:, 2:6:2] - tape[:, 3:6:2])/size
        z = x + 1j*y
        angles.append(np.angle(z))
        widths.append([asin(2*sqrt(2)*eps/abs(v)) for v in z])
    shift = np.angle(np.exp(1j*(angles[0]-angles[1])))
    phase = shift[:, None] + np.sum(widths, axis=0)[:, None]*np.array([-1, 0, 1])
    if gap.min() <= 0 or phase.min() <= 0:
        raise ValueError("Check source branch")
    return gap, phase


def midpoint(g):
    return g/(2*sinh(g/2))


def infer(interval, gap, phase):
    """Invert the measured central characteristic function with its uniform uncertainty."""
    # The exact normalized central transform is strictly decreasing. A noisy finite
    # transform need not be. At each end move only on the indicated inequality.
    def bracket(k):
        target = midpoint(gap[k])
        a, b = 0.0, 2.0
        if not interval(a)[0, k] > target > interval(b)[0, k]:
            raise ValueError("No spectral bracket")
        for _ in range(40):
            f = (a+b)/2
            if interval(f)[0, k] > target:
                a = f
            else:
                b = f
        return a if k == 0 else b

    frequency = np.array([bracket(k) for k in range(3)])
    if frequency[0] <= 0 or np.min(np.diff(frequency)) < 0:
        raise ValueError("Check frequency bounds")
    return frequency, phase/frequency[::-1]


def render(record):
    main = {k: v for k, v in record.items() if k != "counts"}
    counts = ",\n".join("    "+json.dumps(row) for row in record["counts"])
    return json.dumps(main, indent=2)[:-2] + ',\n  "counts": [\n' + counts + "\n  ]\n}\n"


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    record = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(render(record), encoding="utf-8", newline="\n")
    elif render(record) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check spectrum replay")
    spectral = transform(record)
    print(record["literal"])
    for g, p in zip(*source(), strict=True):
        print("Gap, phase", g, p, "frequency and duration", infer(spectral, g, p))
    for f in (0.25, 0.5, 1.0, 2.0):
        print(f, spectral(f))
