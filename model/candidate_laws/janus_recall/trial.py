"""Score withheld field responses from the products of delivered words."""

from collections import Counter
from itertools import combinations
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..janus_carry.trial import check, encoded, neighbours
from ..janus_carry.cycle import compare
from ..janus_carry.reader import signals
from . import law, reader, erasure

RECORD = Path(__file__).with_name("results.json")


class Batch:
    def __init__(self, level, seed, repeat=1):
        self.repeat = repeat
        self.level = level
        self.near = neighbours(level)
        self.first = seed
        self.count = 0
        self.pages = sha256()
        self.journals = sha256()

    def run(self, **prepare):
        seed = self.first + self.count // self.repeat
        self.count += 1
        books = law.settle(self.level, seed, order=seed % 3, **prepare)
        check(books, self.near)
        self.pages.update(encoded(books))
        self.journals.update(sha256(repr(books).encode("ascii")).digest())
        u, v, *rest = signals(books)
        assert u == prepare.get("opening", u) and v == prepare.get("launch", v)
        assert tuple(rest) == reader.predict(self.near, u, v, len(rest))
        return books

    def receipt(self, scores):
        return dict(
            first=self.first,
            count=self.count,
            repeat=self.repeat,
            pages=self.pages.hexdigest(),
            journals=self.journals.hexdigest(),
            scores=dict(scores),
        )


def errors(left, right, exclude=0):
    return sum(
        ((x ^ y) & ~exclude).bit_count() for x, y in zip(left, right, strict=True)
    )


def ordinary(level):
    batch = Batch(level, 14570000 + 1000 * level)
    near = batch.near
    last = (2, 5)[level]
    scores = Counter()
    for _ in range(16):
        u, v, *rest = signals(batch.run())
        selection = reader.recover(near, (v, *rest[:last]))
        if selection is None:
            scores["unresolved"] += 1
            continue
        assert u ^ selection in (0, (1 << len(near)) - 1)
        scores["identified"] += 1
        scores["withheld"] += (len(rest) - last) * len(near)
        for label, hypothesis in (("chosen", selection), ("immediate", 0)):
            guess = reader.predict(near, hypothesis, v, len(rest))
            scores[label] += errors(guess[last:], rest[last:])
    return batch.receipt(scores)


def distances(near, a, when):
    # Positive costs are the measured first changes for adjacent terminals.
    dist = [1000] * len(near)
    dist[a] = 0
    for _ in near:
        old = dist.copy()
        for i, row in enumerate(near):
            for j in row:
                if when[i][j] is not None:
                    dist[j] = min(dist[j], old[i] + when[i][j])
        if old == dist:
            break
    return dist


def path_counts(near, a, when, total):
    counts = [0] * len(near)
    counts[a] = 1
    for i in sorted(range(len(near)), key=total.__getitem__):
        for j in near[i]:
            length = when[i][j]
            assert length in (1, 2)
            if total[i] + length == total[j]:
                counts[j] += counts[i]
    return counts


def releases(level):
    batch = Batch(level, 14572000 + 1000 * level)
    near = batch.near
    n = len(near)
    u, v, *rest = signals(law.settle(level, 14570000 + 1000 * level))
    selection = reader.recover(near, (v, *rest[: (2, 5)[level]]))
    scores = Counter()
    traces = []
    when = []
    for a in range(n):
        actual = signals(batch.run(opening=u, launch=1 << a))[2:]
        if selection is not None:
            for name, hypothesis, swap in (
                ("chosen", selection, False),
                ("immediate", 0, False),
                ("swap", selection, True),
            ):
                estimate = reader.predict(near, hypothesis, 1 << a, len(actual), swap)
                scores[name] += errors(estimate, actual, 1 << a)
        scores["off_site"] += (n - 1) * len(actual)
        for b, past in enumerate(traces):
            for x, y in zip(past, actual, strict=True):
                scores["predictions"] += 1
                scores["active"] += x >> a & 1
                scores["miss"] += (x >> a ^ y >> b) & 1
        traces.append(actual)
        when.append(
            [
                next((t for t, q in enumerate(actual, 1) if q >> b & 1), None)
                for b in range(n)
            ]
        )
    for a in range(n):
        total = distances(near, a, when)
        counts = path_counts(near, a, when, total)
        for b in range(n):
            if a == b:
                continue
            due = total[b]
            seen = when[a][b]
            # Additional test after inspecting failures of shortest sums.
            if due <= len(rest):
                assert bool(counts[b] % 2) == (seen == due)
                scores["even"] += counts[b] % 2 == 0
                scores["multiple_odd"] += counts[b] > 1 and counts[b] % 2 == 1
            if seen is None:
                scores["silent"] += 1
                scores["overdue"] += due <= len(rest)
            else:
                scores["early"] += seen < due
                scores["late"] += seen > due
                scores["on_time"] += seen == due
            if b in near[a]:
                assert seen == 1 + ((u >> a ^ u >> b) & 1)
                scores["direct"] += seen == 1
                scores["delayed"] += seen == 2
            elif set(near[a]).intersection(near[b]):
                scores["second"] += 1
                scores["second_missing"] += seen is None
                scores["second_late"] += seen is not None and seen > due
    return batch.receipt(scores)


def bits(masks, n):
    return np.array([[(v >> i) & 1 for i in range(n)] for v in masks], dtype=np.uint8)


def alternatives(early):
    # Swapping two hidden names leaves the others' entire submatrix fixed.
    # Check whether it changes the full record, and whether even the complete
    # first response would leave the assignment unresolved.
    ties = unseen = 0
    for i, j in combinations(range(early.shape[1]), 2):
        different = early[:, i, :] ^ early[:, j, :]
        different[:, [i, j]] = 0
        changed = different.any(axis=1) | (early[:, i, i] != early[:, j, j])
        unseen += int(changed.any())
        ties += int(not changed[0] and changed[1])
    return {"two_absent": unseen, "same_first": ties}


def erased(level):
    batch = Batch(level, 14576000 + 1000 * level)
    n = len(batch.near)
    u, v, *rest = signals(law.settle(level, 14570001 + 1000 * level))
    # Position, sender, recipient. The apparatus and scorer see the evaluation data.
    actual = np.stack(
        [bits(signals(batch.run(opening=u, launch=1 << a))[2:], n) for a in range(n)],
        axis=1,
    )
    scores = Counter(alternatives(actual[:2]), contact_miss=0)
    for h in range(n):
        live = [i for i in range(n) if i != h]
        order = live + [h]
        early = actual[:2, live, :][:, :, live]
        fast, slow = erasure.decode(*early)
        forecast = erasure.forecast(
            fast, slow, np.eye(n, dtype=np.uint8)[-1], len(rest)
        )
        for label, target in (
            ("sender", actual[:, h, order]),
            ("receiver", actual[:, order, h]),
        ):
            scores[label] += int((forecast != target).sum())
        scores["later"] += forecast[2:].size
        scores["later_active"] += int(actual[2:, h, :].sum())
        scores["later_miss"] += int((forecast[2:] != actual[2:, h, order]).sum())
        # Validate just the reconstructed row incident to the missing home.
        for j, k in enumerate(live):
            stored = (u >> h ^ u >> k) & 1
            if (fast[-1, j], slow[-1, j]) != (
                (1 - stored, stored) if k in batch.near[h] else (0, 0)
            ):
                scores["contact_miss"] += 1
        if h == 0:
            launch = bits([v], n)[0, order]
            expected = bits(rest, n)[:, order]
            scores["ordinary"] = expected.size
            for label, x, y in (
                ("transfer", fast, slow),
                ("control", fast ^ slow, np.zeros_like(slow)),
            ):
                estimate = erasure.forecast(x, y, launch, len(rest))
                scores[label] = int((estimate != expected).sum())
    return batch.receipt(scores)


def probe_changes(before, after):
    """Check page fields directly. Delivery and copied words are checked in Batch."""
    changed = []
    for left, right in zip(
        zip(*before, strict=True), zip(*after, strict=True), strict=True
    ):
        for a, b in zip(left, right, strict=True):
            for p, q in zip(a.reply or (), b.reply or (), strict=True):
                assert (p.q, p.w) == (q.q, q.w)
                assert (p.x != q.x) == (p.y != q.y)
                changed.append(p.x != q.x)
    return bytes(changed)


def launch_contrast(level):
    """Matched inputs test an identity of the law outside the observer protocol."""
    batch = Batch(level, 14578000 + 1000 * level, repeat=2)
    n = len(batch.near)
    background = sum(1 << j for j in range(1, n, 2))
    changes = []
    for opening in (0, 1):
        for other in (0, background):
            before, after = (
                batch.run(opening=opening, launch=other ^ probe) for probe in (0, 1)
            )
            changes.append(probe_changes(before, after))
    base, dense, marked, mixed = changes
    assert base == dense and marked == mixed
    # Positions start at the opening. The first response follows the launch.
    first = slice(6 * n, 9 * n)
    return batch.receipt(
        dict(
            pages=len(base),
            flips=[d.count(1) for d in changes],
            first_difference=sum(
                x != y for x, y in zip(base[first], marked[first], strict=True)
            ),
        )
    )


def cycle():
    batch = Batch(1, 14574000)
    ring = (12, 17, 16, 14)
    before = []
    after = []
    for i, h in enumerate(ring):
        books = batch.run(opening=1, launch=1 << h)
        before.append(compare(books[ring[(i + 1) % 4]], 80))
        after.append(compare(books[ring[i - 1]], 80))
    return batch.receipt({"previous": before, "following": after})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable book checks")
    results = {}
    for i in (0, 1):
        for experiment in (ordinary, releases, erased, launch_contrast):
            key = experiment.__name__ + str(i)
            results[key] = experiment(i)
            print(key, results[key]["scores"], flush=True)
    results["cycle"] = cycle()
    print(results["cycle"]["scores"])
    RECORD.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
