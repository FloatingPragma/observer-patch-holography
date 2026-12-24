"""Source responses from two actual Hinge releases with a local opening change."""

from collections import Counter, deque
from hashlib import sha256
import json

import numpy as np

from .. import law
from .antipodes import check, never
from ..run import targets
from ..screen import Screen


def toggle(screen, opening, h, k):
    result = opening.copy()
    result[h, k] *= -1
    result[screen.across[h, k], screen.back[h, k]] *= -1
    return result


def distance(screen, h):
    d = np.full(screen.n_homes, -1)
    d[h] = 0
    queue = deque([h])
    while queue:
        u = queue.popleft()
        for v in screen.across[u]:
            if d[v] < 0:
                d[v] = d[u] + 1
                queue.append(v)
    assert np.all(d >= 0)
    return d


def release(screen, opening, target, reverse, steps, digest):
    rank = np.arange(screen.n_corners)[::-1] if reverse else None
    signs, _, counts = law.settle_one_by_one(
        screen, opening, target, root=7 if reverse else 0, rank=rank
    )
    wiring = law.wiring(screen, signs)
    words = law.start(screen, counts).ravel().tolist()
    book = []
    for _ in range(steps):
        words = law.step_one_by_one(*wiring, words)
        book.append(words)
    digest.update(json.dumps(book, separators=(",", ":")).encode())
    return np.array(book, dtype=object).reshape(steps, -1, 3)


def launches(screen, book):
    outgoing = abs(book[0][screen.across, screen.back])
    assert np.all(outgoing == outgoing[:, :1]) and (outgoing > 0).all()
    assert not np.any(outgoing % 3)
    return outgoing[:, 0] // 3


def response(screen, h, original, changed):
    q = launches(screen, original)
    assert np.array_equal(q, launches(screen, changed))
    difference = original - changed
    difference[:, h] = original[:, h] + changed[:, h]
    assert not np.any(difference % (2 * q[h]))
    return difference // (2 * q[h])


def predict(screen, h, book):
    """Check by linear evolution, separate from the measured response."""
    signs = -np.sign(book[0])
    x = np.zeros_like(book[0])
    x[h] = 1
    predicted = []
    for _ in book:
        x = law.step(screen, signs, x)
        predicted.append(x)
    return np.array(predicted)


def openings(screen, target, digest):
    probe = law.opening(screen, 14130110)
    blank = -np.sign(release(screen, probe, target, False, 1, digest)[0]).astype(
        np.int8
    )
    parent, _ = law.tree(screen, 0)
    ids = np.flatnonzero(parent >= 0)
    h, k = screen.slot(ids, parent[ids])
    return [
        blank,
        toggle(screen, blank, h[0], k[0]),
        toggle(screen, blank, h, k),
        law.opening(screen, 14130111),
    ]


def survey(level, rule):
    s = Screen(level)
    sources = list(range(20)) if level == 0 else [0, 1, 7, s.n_homes - 1]
    distances = {h: distance(s, h) for h in sources}
    steps = max(16, 2 * int(max(d.max() for d in distances.values())))
    target = targets(s, rule)
    digest = sha256()
    controls = Counter()
    receivers = {}
    baseline = {}
    energy = []
    for setting, opening in enumerate(openings(s, target, digest)):

        def run(start):
            return release(s, start, target, setting == 3, steps, digest)

        original = run(opening)
        q = launches(s, original)
        energy.append(3 * int(q @ q))
        for h in sources:
            pair = run(toggle(s, opening, h, np.arange(3)))
            got = response(s, h, original, pair)
            assert np.array_equal(got, predict(s, h, original))
            if setting == 0:
                baseline[h] = got
                active = np.any(got != 0, axis=(0, 2))
                means = np.any(got.sum(axis=-1) != 0, axis=0)
                d = distances[h]
                opposite, sign = check(s, original[0])
                no_mean, no_word = never(s, original[0], h)
                assert np.array_equal(~active, no_word)
                assert np.array_equal(~means, no_mean)
                if sign == -1:
                    assert no_mean[opposite[h]]
                if level == 0:
                    assert not active[d == 5].any()
                    assert not means[d >= 4].any()
                receivers[str(h)] = dict(
                    radius=int(d.max()),
                    no_word=np.flatnonzero(~active).tolist(),
                    no_mean=np.flatnonzero(~means).tolist(),
                )
                broken = run(toggle(s, opening, h, np.arange(2)))
                broken_diff = original - broken
                broken_diff[:, h] = original[:, h] + broken[:, h]
                controls["broken_detected"] += int(
                    not np.array_equal(broken_diff, 2 * q[h] * got)
                )
            else:
                if setting < 3:
                    assert np.array_equal(got, baseline[h])
                assert np.array_equal(abs(got), abs(baseline[h]))
                controls["compared_words"] += int(got.size)
                unscaled = abs(original[0] - pair[0])
                unscaled[h] = abs(original[0, h] + pair[0, h])
                changed = not np.array_equal(unscaled, 6 * abs(baseline[h][0]))
                assert changed == (q[h] != 3)
                controls["unscaled_change"] += int(changed)
    assert energy[1] - energy[0] == 42
    return dict(
        steps=steps,
        energy=energy,
        controls=dict(controls),
        receivers=receivers,
        sha256=digest.hexdigest(),
    )


def all_sources(level, rule):
    """Measure all antipodes on a settled blank. No predictor in this reader."""
    s = Screen(level)
    steps = {1: 22, 2: 46}[level]
    target = targets(s, rule)
    digest = sha256()
    blank = openings(s, target, digest)[0]
    original = release(s, blank, target, False, steps, digest)
    p, epsilon = check(s, original[0])
    result = Counter()
    for h, v in enumerate(p):
        paired = release(
            s, toggle(s, blank, h, np.arange(3)), target, False, steps, digest
        )
        diff = response(s, h, original, paired)[:, v, :]
        for name, signal in (
            ("means", diff.sum(axis=1)),
            ("words", np.any(diff != 0, axis=1)),
        ):
            seen = np.flatnonzero(signal)
            first = int(seen[0] + 1) if len(seen) else 0
            result[f"{name}_{first}"] += 1
    return dict(
        steps=steps,
        square=epsilon,
        counts=dict(sorted(result.items())),
        sha256=digest.hexdigest(),
    )


def lifts():
    records = {}
    for level in (3, 4):
        for rule in ("hinge", "flat"):
            s = Screen(level)
            digest = sha256()
            words = release(
                s, law.opening(s, 14130111), targets(s, rule), True, 1, digest
            )
            _, epsilon = check(s, words[0])
            records[f"{level}-{rule}"] = dict(square=epsilon, sha256=digest.hexdigest())
    return records


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    return dict(
        lifts=lifts(),
        opposite={
            f"{level}-{rule}": all_sources(level, rule)
            for level in (1, 2)
            for rule in ("hinge", "flat")
        },
        selected={
            f"{level}-{rule}": survey(level, rule)
            for level in range(3)
            for rule in (("hinge", "flat") if level else ("hinge",))
        },
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
