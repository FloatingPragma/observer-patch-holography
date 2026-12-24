"""Calibrated sign comparisons on settled patches and a separate withheld exposure."""

from collections import Counter
from hashlib import sha256
from fractions import Fraction as Q
import json
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from ..hinge_corners.read import calibrate
from .kernel import release
from . import link_pair, link_single
from .link_response import side, solve, predict, launch

PREPARATIONS = ((0, 0, 14130266), (1, 12, 14130267), (2, 7, 14130268), (3, 5, 14130269))


def masks(s):
    colours = []
    for h in range(s.n_homes):
        seen = {h}
        for _ in range(4):
            seen.update(s.across[list(seen)].ravel())
        used = {colours[g] for g in seen if g < h}
        colours.append(next(i for i in range(len(used) + 1) if i not in used))
    rows = 1 << max(colours).bit_length()
    return np.array(
        [[(-1) ** ((j & k).bit_count()) for k in colours] for j in range(rows)],
        dtype=np.int8,
    )


def compare(s, gain, books):
    h, k = s.sides()
    pairs = np.empty_like(s.across, dtype=object)
    for i, a in zip(h, k, strict=True):
        j, b = s.across[i, a], s.back[i, a]
        x = side(books[:, :, i], a, gain)
        y = side(books[:, :, j], b, gain)
        u, v = solve(x, y)
        pairs[i, a] = u
        pairs[j, b] = v
    if np.any(pairs != pairs[:, :1]):
        raise ValueError("Other neighbours disagree")
    return pairs[:, 0]


def run(level, root, seed, control=False, short=False):
    s = Screen(level)
    initial = law.opening(s, seed)
    digest = sha256()

    def exposed(mask, t):
        op = initial * mask[:, None] * mask[s.across]
        if control:
            _, b, sha = prepared(s, op, t, root=root)
        else:
            b, sha = release(s, op, t, root=root)
        digest.update(bytes.fromhex(sha))
        return b

    if short:
        books = np.stack([exposed(mask, 2) for mask in link_pair.columns(s)])
        h, k = s.sides()
        i, j = h[0], s.across[h[0], k[0]]
        two = np.stack([books[0], exposed(link_pair.outside(s, i, j), 2)])
        gain, rates = link_pair.measure(s, books, two)
        g, h, _ = link_single.read(books[0], s.across, s.back)
        if gain != g or np.any(h != rates):
            raise ValueError("Single exposure disagrees")
    else:
        books = np.stack([exposed(mask, 3) for mask in masks(s)])
        gain = calibrate(s, books[0, :2], False)
        rates = compare(s, gain, books)
    hidden = 1 - 2 * (law.splitmix(seed + 1000, s.n_homes) & 1).astype(np.int8)
    held = exposed(hidden, 10)
    prediction = predict(held[0], gain, rates, s.across, s.back)
    observed = held[1:].sum(axis=(2, 3))
    if (observed != prediction).any():
        raise ValueError("Missed continuation")
    uniform = predict(
        held[0], gain, np.full(len(rates), Q(1, 5), dtype=object), s.across, s.back
    )
    # Compare calibration with the launch sums only now.
    q = launch(held[0], gain, s.across, s.back)
    old = abs(held[0, s.across, 0, s.back]).sum(axis=1) // gain
    if not (rates * (5 if control else q - 1) == 1).all():
        raise ValueError("Count relation fails")
    return dict(
        level=level,
        root=root,
        seed=seed,
        control=control,
        sha256=digest.hexdigest(),
        exposures=len(books),
        gain=gain,
        sides=len(s.sides()[0]),
        rates=dict(sorted(Counter(map(str, rates)).items())),
        held=observed.size,
        wrong_slots=int(np.count_nonzero(old != q)),
        constant_misses=int(np.count_nonzero(uniform != observed)),
    )


def ordinary(level, root, seed, control=False):
    s = Screen(level)
    rank = np.arange(s.n_corners)[::-1] if level % 2 else None
    opening = law.opening(s, seed)
    if control:
        _, book, digest = prepared(s, opening, 10, root, rank)
    else:
        book, digest = release(s, opening, 10, root, rank)
    gain, rates, local = link_single.read(book[:2], s.across, s.back)
    estimates = predict(book[0], gain, rates, s.across, s.back)[1:]
    observed = book[2:].sum(axis=(2, 3))
    if np.any(estimates != observed):
        raise ValueError("Missed ordinary release")
    mixed = link_single.audit_rings(s, book[0], gain, local)
    q = launch(book[0], gain, s.across, s.back)
    if (
        gain != (5 if control else 315)
        or not (rates * (5 if control else q - 1) == 1).all()
    ):
        raise ValueError("Failed external check")
    return dict(
        level=level,
        root=root,
        reverse=bool(level % 2),
        seed=seed,
        control=control,
        sha256=digest,
        gain=gain,
        calibrators=len(local) - local.count(None),
        mixed=mixed,
        rates=dict(sorted(Counter(map(str, rates)).items())),
        held=observed.size,
    )


def survey(control=False, mode="panel"):
    if mode == "single":
        return [ordinary(l, r, seed + 8, control) for l, r, seed in PREPARATIONS]
    if mode not in ("panel", "short"):
        raise ValueError("Unknown preparation")
    short = mode == "short"
    return [run(l, r, seed + 4 * short, control, short) for l, r, seed in PREPARATIONS]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--mode", choices=("panel", "short", "single"), default="panel")
    print(json.dumps(survey(**vars(parser.parse_args())), indent=2))
