"""Recover the contact map from unordered visit flags in the returns to one home."""

from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
import sys

import numpy as np

from ...receipts import same
from ...geometry import ball
from .. import dipole
from ..energy_clock import bounds, echo, landmarks as lm, prepare, profile

OUT = Path(__file__).with_suffix(".json")
DATA = OUT.with_name("flags.json.gz")


def replay():
    """Re-read the two existing blocks. Retain no route, edge, clock or range labels."""
    ledger = (prepare.prepare("A", "A", extra=lm.ORIGIN).reserve2 - 6).tolist()
    stream = lm.attempts(Random(lm.SEED), lm.contacts(), ledger)
    r = float(profile.R)
    result = []
    archive = lm.verify()
    for ref in archive["blocks"]:
        steps = merges = waits = 0
        counts = dict.fromkeys(lm.TARGET, 0)
        for _ in range(lm.BLOCK):
            seen, here, weight = 0, lm.ORIGIN, 1.0
            while True:
                a, b, h, paid = next(stream)
                if a != here:
                    continue
                p = echo.D * echo.Z**h
                weight *= r / p if paid else (1 - r) / (1 - p)
                if not paid:
                    waits += 1
                    continue
                steps += 1
                merges += int(h > 0)
                here = b
                if b == lm.ORIGIN:
                    break
                seen |= 1 << b
            for t in counts:
                counts[t] += (seen >> t) & 1
            result.append([seen, weight])
        assert (steps, merges, waits) == (ref["steps"], ref["merges"], ref["waits"])
        assert all(counts[t] == ref["measurements"][str(t)]["hits"] for t in counts)
    return result


def second_moment(adj):
    """Rational certificate for the entire product, including the payment home."""
    ids = [i for i in range(20) if i != lm.ORIGIN]
    matrix = 3 * np.eye(20, dtype=int)
    matrix[np.arange(20)[:, None], adj] -= 1
    reduced = matrix[np.ix_(ids, ids)]
    T = np.rint(np.linalg.solve(reduced, np.full(19, 3))).astype(int)
    assert np.all(reduced @ T == 3) and T.min() > 0
    costs = dict(zip(ids, T.tolist(), strict=True))
    costs[lm.ORIGIN] = 0
    r = profile.R
    rates = [[Q(end, bounds.F) for end in bounds.ready(h)] for h in range(3)]
    # At least one of three halves is at the current sender.
    possibilities = [x for x in product(range(3), repeat=3) if sum(x) <= 2]
    gaps = []
    for i in range(20):
        here = Q(4) if i == lm.ORIGIN else 1 + Q(costs[i], 10)

        def envelope(j, h):
            follow = 1 + Q(costs[j], 10)
            return max(
                r * r * follow / p + (1 - r) ** 2 * here / (1 - p) for p in rates[h]
            )

        gaps.append(
            here - max(sum(map(envelope, adj[i], x)) for x in possibilities) / 3
        )
    assert min(gaps) > 0
    return dict(max_steps=int(max(T)), margin=float(min(gaps)))


def decode(origin, flags, weights, independent=False):
    """Only the observing home, bit sets and one weight per completed report."""
    count = flags.shape[1]
    targets = np.arange(count) != origin
    x = flags[:, targets]
    both = x.T @ (weights[:, None] * x) / weights.sum()
    hit = both.diagonal().copy()
    if independent:
        both = np.outer(hit, hit)
        np.fill_diagonal(both, hit)
    union = hit[:, None] + hit[None, :] - both
    radial = 1 / (3 * hit)
    branch = radial[:, None] - 1 / (3 * union)
    assert np.min(branch) >= -1e-12
    lengths = np.sqrt(np.maximum(branch, 0))
    R = np.zeros((count, count))
    R[origin, targets] = R[targets, origin] = radial
    R[np.ix_(targets, targets)] = (lengths + lengths.T) ** 2
    np.fill_diagonal(R, 0)
    constant = np.ones_like(R) / count
    center = np.eye(count) - constant
    G = -center @ R @ center / 2
    L = np.linalg.inv(G + constant) - constant
    return R, L, G


def directions(G):
    values, vectors = np.linalg.eigh(G)
    spectrum = values[:0:-1]
    assert abs(values[0]) < 1e-11 and spectrum[-1] > 0
    ratios = spectrum[:-1] / spectrum[1:]
    rank = 1 + int(np.argmax(ratios))
    rays = vectors[:, -rank:]
    rays = rays / np.linalg.norm(rays, axis=1)[:, None]
    return rank, float(ratios.max()), rays @ rays.T


def summary(result, actual, contacts, bills, reference):
    R, L, G = result
    match = -L > 0.5
    np.fill_diagonal(match, False)
    adj = actual < 0
    edges = np.where(np.triu(adj))
    away = np.where(np.triu(~adj, 1))
    nearest = np.argsort(R, axis=1)[:, 1:4]
    potential = G[:, 13] - G[:, 0]
    forecast = np.array([potential[i] - potential[j] for i, j in contacts])
    residual = forecast - bills
    rank, gap, angles = directions(G)
    upper = np.triu_indices(len(G), 1)
    delta = (angles - reference)[upper]
    return dict(
        correct=int(np.triu(match & adj).sum()),
        spurious=int(np.triu(match & ~adj).sum()),
        weakest_edge=float((-L)[edges].min()),
        strongest_other=float((-L)[away].max()),
        max_edge_resistance=float(R[edges].max()),
        min_other_resistance=float(R[away].min()),
        nearest_three_correct=int(adj[np.arange(len(R))[:, None], nearest].sum()),
        directions=dict(
            modes=rank,
            gap=gap,
            rms_cosine=float(np.sqrt(np.mean(delta**2))),
            max_cosine_error=float(np.max(abs(delta))),
            antipodes=int(np.sum(angles.argmin(axis=1) == reference.argmin(axis=1))),
        ),
        work_rms=float(np.sqrt(np.mean(residual**2))),
        work_max=float(np.max(abs(residual))),
        smallest_centered_eigenvalue=float(np.linalg.eigvalsh(G)[1]),
        work=forecast.tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress(DATA.read_bytes())
    rows = json.loads(raw)
    assert len(rows) == 2 * lm.BLOCK
    masks, weights = zip(*rows, strict=True)
    W = np.array(weights)
    flags = ((np.asarray(masks)[:, None] >> np.arange(20)) & 1).astype(float)
    assert not flags[:, lm.ORIGIN].any() and np.all(W > 0)
    estimates = dict(
        weighted=decode(lm.ORIGIN, flags, W),
        raw=decode(lm.ORIGIN, flags, np.ones_like(W)),
        independent=decode(lm.ORIGIN, flags, W, True),
        first=decode(lm.ORIGIN, flags[: lm.BLOCK], W[: lm.BLOCK]),
        last=decode(lm.ORIGIN, flags[lm.BLOCK :], W[lm.BLOCK :]),
    )
    # Open the contact and signed-work answers only after reconstruction.
    _, inc, _ = prepare.graph()
    actual = inc @ inc.T
    _, _, n = ball.bearings()
    reference = n @ n.T
    survey = dipole.verify()["probes"]
    contacts = survey["order"]
    bills = np.array(
        [
            sum(r["costs"][k][0] - r["costs"][k][1] for r in survey["routes"]) / 24
            for k in range(30)
        ]
    )
    return dict(
        uncompressed_sha256=sha256(raw).hexdigest(),
        second_moment=second_moment(lm.contacts()),
        reports=len(rows),
        mean_weight=float(W.mean()),
        mean_square=float(W @ W / len(W)),
        **{
            k: summary(v, actual, contacts, bills, reference)
            for k, v in estimates.items()
        },
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Visit readings changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        DATA.write_bytes(
            gzip.compress(json.dumps(replay(), separators=(",", ":")).encode(), mtime=0)
        )
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    elif sys.argv[1:] == ["--replay"]:
        assert __debug__ and replay() == json.loads(gzip.decompress(DATA.read_bytes()))
        print("Both return blocks match")
    else:
        print(json.dumps(verify(), indent=2))
