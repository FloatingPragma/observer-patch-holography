"""Blind identification from the homes' first averages at two openings."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .pairs import change_frame
from .replay import predict, release, update


def means(screen, signs, counts):
    return -(signs * counts[screen.across]).sum(axis=1)


def identify(screen, first, second):
    """Recover signs from two scalar reports per home, with no count input."""
    if not screen.level:
        raise ValueError("Need a refined screen")
    old = Screen(screen.level - 1)
    outer = np.arange(screen.n_homes).reshape(-1, 4)[:, :3].ravel()
    centres = screen.across[outer, 1]
    difference = second[outer] - first[outer]
    pair = second[outer] + first[outer]
    if not np.all(np.isin(np.abs(difference), (6, 8, 10))):
        raise ValueError("Invalid change on a spoke")
    if np.any(np.ptp(np.abs(difference).reshape(-1, 3), axis=1)):
        raise ValueError("Spokes disagree about the centre count")
    if not np.all(np.isin(np.abs(pair), (0, 2, 4, 12, 14, 16, 18, 20))):
        raise ValueError("Invalid pair of outer readings")
    signs = np.zeros_like(screen.across, dtype=np.int8)
    signs[outer, 1] = np.sign(difference)
    signs[centres, screen.back[outer, 1]] = -signs[outer, 1]
    # The two outer signs agree iff the sum is large. Pick one free
    # orientation per old ring and propagate its consecutive products.
    product = np.zeros(screen.n_homes, dtype=np.int8)
    product[outer] = np.where(np.abs(pair) >= 12, 1, -1)
    _, starts = np.unique(screen.homes[outer, 0], return_index=True)
    for start in outer[starts]:
        h = start
        sign = 1
        while True:
            signs[h, 2] = sign
            signs[h, 0] = sign * product[h]
            sign = -signs[h, 0]
            h = screen.across[h, 0]
            if h == start:
                break
        if sign != 1:
            raise ValueError("Inconsistent ring products")
    provisional = law.votes(screen, signs)
    # A ring reversal affects two midpoints of any incident triangle.
    mids = screen.homes[outer, 1].reshape(-1, 3)
    vote = int(provisional[mids[0]].prod())
    rule = "hinge" if vote == 1 else "flat"
    parent, order = law.tree(old, 0)
    factor = np.zeros(old.n_corners, dtype=np.int8)
    factor[0] = provisional[0]  # one pentagon is the anchor
    for layer in order[1:]:
        before = parent[layer]
        midpoint = mids[old.slot(layer, before)]
        factor[layer] = factor[before] * vote * provisional[midpoint]
    signs[outer, 0] *= factor[screen.homes[outer, 0]]
    signs[outer, 2] *= factor[screen.homes[outer, 0]]
    if not np.array_equal(law.votes(screen, signs), targets(screen, rule)):
        raise ValueError("Remaining corner votes disagree")
    if np.any((np.abs(pair) >= 12) & (signs[outer, 0] * pair > 0)):
        raise ValueError("Wrong orientation on an agreeing pair")
    return rule, signs


def cap_vote(screen, first):
    """Distinguish the two uniform votes from one cap of first means."""
    if screen.level < 2:
        raise ValueError("This cap needs Level 2 or above")
    root_faces = np.any(Screen(0).homes == 0, axis=1)
    cap = np.zeros(screen.n_corners, dtype=bool)
    cap[screen.homes[np.repeat(root_faces, 4**screen.level)]] = True
    inside = cap[screen.homes]
    keep = inside.sum(axis=1) >= 2
    # Check the boundary cancellation using addresses alone.
    excess = inside != keep[:, None]
    assert np.array_equal(excess, excess[screen.across, screen.back])
    assert excess.sum() == 10 * 2**screen.level
    assert np.count_nonzero(cap & (screen.ring_size == 6)) % 2 == 1
    read = first[keep]
    if not np.all((np.abs(read) >= 1) & (np.abs(read) <= 15) & (np.abs(read) != 8)):
        raise ValueError("Impossible first mean")
    return int(np.prod(np.where(np.abs(read) <= 7, np.sign(read), -np.sign(read))))


def check(screen, rule, seed, uniform):
    target = targets(screen, rule)
    root, rank = (
        (0, None)
        if seed == 17389
        else (screen.n_corners - 1, np.arange(screen.n_corners)[::-1])
    )
    start = law.opening(screen, seed)
    if uniform:
        start, _, _ = law.settle_one_by_one(screen, start, target, root, rank)
    other = change_frame(screen, start, np.arange(3, screen.n_homes, 4))
    a, b = [release(screen, x, target, root, 6, rank) for x in (start, other)]
    assert np.array_equal(a[0], b[0])
    counts = a[0][:, 0]
    if uniform:
        assert np.all(counts == 3)
    first, second = (rows[1].sum(axis=1) // 3 for rows in (a, b))
    found, signs = identify(screen, first, second)
    assert found == rule
    if screen.level >= 2:
        assert cap_vote(screen, first) == (1 if rule == "hinge" else -1)
    assert np.array_equal(means(screen, signs, counts), first)
    changed = change_frame(screen, signs, np.arange(3, screen.n_homes, 4))
    assert np.array_equal(means(screen, changed, counts), second)
    batch = np.repeat(counts[:, None], 3, axis=1)
    for words in a[1:]:
        batch = predict(screen, signs, batch)
        assert np.array_equal(batch, words)
    digest = sha256()
    for rows in (a, b):
        update(digest, rows)
    return digest.hexdigest()


def collect():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    report = {}
    for level in range(1, 6):
        screen = Screen(level)
        for rule in ("hinge", "flat"):
            report[f"{level}-{rule}"] = [
                check(screen, rule, seed, uniform)
                for seed in (17389, 880301)
                for uniform in (False, True)
            ]
    return report


if __name__ == "__main__":
    report = collect()
    assert report == json.loads(Path(__file__).with_name("means.json").read_text())
    print(len(report) * 4, "identified pairs")
