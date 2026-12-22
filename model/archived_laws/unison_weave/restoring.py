"""Bound the restoring gain without prescribing a round metric or pin strength."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.stats import chi2, norm

from ..unison.round_screen import geometry, receive
from ..unison.round_screen.spectra.identification import archive, uniform
from . import pin
from .law import BOOKINGS, HERE


def classes(faces):
    """Orthonormal indicators of equal sorted subdivision labels."""
    triangles = np.asarray(faces)
    pairs = np.stack((triangles, np.roll(triangles, -1, axis=1)), axis=-1)
    edges = np.unique(np.sort(pairs.reshape(-1, 2), axis=1), axis=0)
    n = int(np.sqrt(len(triangles) // 20))
    labels, _ = geometry._labels(triangles, edges, n)
    _, group, counts = np.unique(np.sort(labels, axis=1), axis=0,
                                 return_inverse=True, return_counts=True)
    return np.eye(len(counts))[group.ravel()] / np.sqrt(counts)


def contrasts(faces, bundle):
    """All sine rows on consecutive boundaries, within each symmetry class."""
    opened, rates, closed, pulse = np.moveaxis(bundle, -1, 0)
    if np.any(pulse) or len(rates) < 2:
        raise ValueError("need consecutive unlaunched reports")
    basis = classes(faces)
    indices = np.arange(1, len(rates))
    spectrum = 4*np.sin(np.pi*indices/(2*len(rates)))**2

    def transform(sequence):
        return dst(sequence @ basis, axis=0, type=1, norm="ortho")

    return (transform(rates[:-1] - rates[1:]), transform((closed[:-1]+opened[1:])/2),
            spectrum, indices, basis.mean(axis=0)*np.sqrt(len(basis)))


def excludes(left, right, variance, pooled, individual, mean=None):
    """Certify an interval by a positive lower bound for every common direction.

    Each chord of normalized residual matrices has the same row denominators.
    A tangent at its middle bounds its Gram matrix from below on that chord.
    A failed search is inconclusive, including near numerical equality.
    """
    root = np.sqrt(variance)[:, None]
    middle = ((left + right) / 2) / root
    shift = ((right - left) / 2) / root
    gram = middle.T @ middle
    cross = middle.T @ shift
    slope = cross + cross.T
    values, vectors = np.linalg.eigh(gram)
    margin = 1e-9 * max(pooled, values[-1])

    def positive(base, derivative, threshold):
        return all(np.linalg.eigvalsh(base + sign*derivative)[0] > threshold + margin
                   for sign in (-1, 1))

    if values[0] > pooled and positive(gram, slope, pooled):
        return True
    if mean is not None:
        # A coefficient of variation at most one gives squared cosine >= 1/2.
        penalty = .5*np.eye(len(gram)) - np.outer(mean, mean)
        for t in (1., 4., 16., 64., 256., 1024., 4096.):
            if positive(gram+t*pooled*penalty, slope, pooled):
                return True
    # The full set and each individual sine row must pass at the same direction.
    # A nonnegative linear combination suffices to show incompatibility.
    worst = np.argmax(np.abs(middle @ vectors[:, 0]))
    r, d = middle[worst], shift[worst]
    if (r @ vectors[:, 0])**2 <= individual and values[0] <= pooled:
        return False
    extra = np.outer(r, r)
    change = np.outer(r, d) + np.outer(d, r)
    for weight in (1., 4., 16., 64., 256., 1024., 4096.):
        if positive(gram + weight*extra, slope + weight*change, pooled + weight*individual):
            return True
    return False


def invert(y, x, floor, rate_error, risk, mean=None):
    """Cover the whole real axis including both unbounded tails via 1/b."""
    pooled = chi2.isf(risk/2, len(y))
    individual = norm.isf(risk/(4*len(y)))**2
    keep = []

    def search(lo, hi, inverse, depth):
        if inverse:
            left, right = lo*y-x, hi*y-x
            variance = max(lo*lo, hi*hi)*floor + rate_error
        else:
            left, right = y-lo*x, y-hi*x
            variance = floor + max(lo*lo, hi*hi)*rate_error
        if excludes(left, right, variance, pooled, individual, mean):
            return
        if depth:
            mid = (lo+hi)/2
            search(lo, mid, inverse, depth-1)
            search(mid, hi, inverse, depth-1)
        elif inverse:
            keep.append((1/hi if hi else -np.inf, 1/lo if lo else np.inf))
        else:
            keep.append((lo, hi))

    for lo, hi in ((-1., 0.), (0., 1.)):
        search(lo, hi, True, 5)
        search(lo, hi, False, 10)
    result = []
    for lo, hi in sorted(keep):
        if result and lo == result[-1][1]:
            result[-1][1] = hi
        else:
            result.append([lo, hi])
    return [[v if np.isfinite(v) else None for v in pair] for pair in result]


def calibrate(rows, risk):
    def total(name):
        return np.sum([row["stats"][name] for row in rows], axis=0)
    s = pin.precision(total("pin") + total("edge"), risk)["interval"]
    a = pin.interval(total("drift"), risk)
    low = [entry for row in rows for entry in row["stats"]["low"]]
    return s, a, pin.recoil(low, s, a, risk)


def compare(rows, risk):
    s, a, recoil = calibrate(rows, risk)
    result = dict(precision=s, drift=a, recoil=recoil)
    if not recoil or recoil.get("empty"):
        return result
    series = [r["contrasts"] for r in rows]
    mean = series[0][-1]
    if not all(np.array_equal(item[-1], mean) for item in series):
        raise ValueError("different subdivision classes")
    y, x, lam, indices = [np.concatenate(part) for part in
                          zip(*(r[:-1] for r in series), strict=True)]
    variance = lam/(2*s[0]) + recoil["abs_pin"][1]**2*s[1]/2
    result.update(dimension=y.shape[1], rows=len(y))
    for label, direction in (("free", None), ("spread", mean)):
        limits = {}
        for bank, chosen in (("first16", indices <= 16), ("all", indices > 0)):
            limits[bank] = invert(y[chosen], x[chosen], variance[chosen],
                                  1/(2*s[0]), risk, direction)
        limits["joint"] = uniform.intersect(limits["all"], limits["first16"])
        result[label] = limits
    return result


WEAVE = "f89c3996813c0d3283445af053bc11856ccbd0945da0d834d0077f4eb75dc678"
# Seven groups, three calibration comparisons and two force banks each.
RISK = .05 / 35


def weave(level, seed):
    key = f"L{level}-{seed}"
    manifest = (HERE / "manifest.json").read_bytes()
    if sha256(manifest).hexdigest() != WEAVE:
        raise ValueError("unexpected Weave manifest")
    row = json.loads(manifest)[key]
    folder = HERE / "records" / key
    for name in ("home.json", "pass.npz", "versions.npz"):
        if sha256((folder / name).read_bytes()).hexdigest() != row["files"][name]:
            raise ValueError("Weave file changed")
    log, tape, receipts = receive.both(seed, folder=folder)
    if (log["level"] != level or list(receipts.values()) != row["receipts"]
            or log["passes"] != row["writes"] or "lab" in tape
            or {0, 2}.issubset(log["final_loads"])):
        raise ValueError("different Weave settlement")
    info = dict(run=key, manifest=WEAVE, writes=row["writes"],
                receivers=[r["receiver"] for r in row["receipts"]],
                active=receipts["first"]["active_sha256"])
    return log["faces"], tape, info


def group(source, level, runs):
    rows = []
    for current, seed in runs:
        if current == level:
            faces, tape, info = source(level, seed)
            rows.append(dict(info=info, stats=pin.statistics(tape),
                             contrasts=contrasts(faces, tape["rate"])))
    longest = max(rows, key=lambda row: row["info"]["writes"])
    rest = [r for r in rows if r is not longest]
    return dict(level=level, sources=[r["info"] for r in rows], full=compare(rows, RISK),
                longest=longest["info"]["run"], without_longest=compare(rest, RISK))


def run(root):
    def arc(level, seed):
        faces, tape, _, _, info = archive.reports(root, level, seed)
        return faces, tape, info

    return dict(spectra=archive.PULSE, unforced=archive.QUIET, weave_manifest=WEAVE,
                risk=RISK, weave=[group(weave, l, BOOKINGS) for l in (1, 2)],
                arc=[group(arc, l, archive.RUNS) for l in range(5)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
