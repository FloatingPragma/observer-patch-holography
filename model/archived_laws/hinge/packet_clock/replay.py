"""Audit only received words. Replay controller is independent of the decoder."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import numpy as np

from .. import law
from ..screen import Screen
from .code import decode, locate
from .ordinal import advance, certify, slow, position

HERE = Path(__file__).parent
REFERENCE = HERE.parent / "records" / "reference_20.json"


def old_books():
    runs = json.loads(REFERENCE.read_bytes())["runs"]
    for seed, entry in runs.items():
        for h in range(20):
            arrivals = sorted(
                (int(edge.split(",")[0]), col)
                for edge, col in entry["sent"].items()
                if int(edge.split(",")[1]) == h
            )
            assert len(arrivals) == 3
            yield seed, h, tuple(zip(*(col for _, col in arrivals), strict=True))


def fresh(seed, reverse, steps=128):
    s = Screen(0)
    rank = np.arange(s.n_corners)[::-1] if reverse else None
    signs, _, counts = law.settle_one_by_one(
        s, law.opening(s, seed), root=7 if reverse else 0, rank=rank
    )
    wiring = law.wiring(s, signs)
    words = law.start(s, counts).ravel().tolist()
    homes = [[] for _ in range(s.n_homes)]
    for _ in range(steps):
        words = law.step_one_by_one(*wiring, words)
        for h, book in enumerate(homes):
            book.append(tuple(words[3 * h : 3 * h + 3]))
    return [tuple(x) for x in homes]


def code_checks(prefix, counts):
    for j in (0, 1):
        block = prefix[j::2]
        for pair in combinations(range(4), 2):
            erased = [x if i in pair else None for i, x in enumerate(block)]
            assert decode(j == 0, erased) == block
            counts["two_erased"] += 1
        for t in range(4):
            altered = list(block)
            altered[t] = tuple(
                n + d for n, d in zip(block[t], (11, -9, 4), strict=True)
            )
            assert decode(j == 0, altered) == block
            counts["one_corrupt"] += 1
    for t in range(8):
        received = prefix[:t] + prefix[t + 1 :]
        matches = list(locate(received))
        assert (t, prefix) in matches
        if len(matches) == 1:
            counts["located"] += 1
        elif len(set(x for _, x in matches)) == 1:
            counts["ambiguous_position"] += 1
        else:
            counts["ambiguous_book"] += 1


def confirm_transport(addressed):
    a = np.zeros((20, 20), dtype=np.int64)
    for h, row in enumerate(addressed):
        for j, word in row:
            a[h, j] = int(np.sign(word))
    assert np.array_equal(a, -a.T) and np.all((a * a).sum(axis=1) == 3)
    eye = np.eye(20, dtype=np.int64)
    assert not np.any((a @ a + eye) @ (a @ a + 6 * eye))


def check_late(book, counts):
    stamps = [position(book[i : i + 6]) for i in range(len(book) - 5)]
    assert all(v - u == 1 for u, v in zip(stamps, stamps[1:]))
    assert stamps[-1] - stamps[0] == len(book) - 6
    counts["recovered_steps"] += len(stamps) - 1
    counts["recovered_books"] += 1
    counts["missing_band"] += sum(slow(*book[t : t + 5 : 2]) is None for t in (0, 1))


def inspect(book, counts):
    counts["books"] += 1
    code_checks(book[:8], counts)
    check_late(book, counts)
    six, four = certify(book[:8])
    result = {}
    for w, proof in ((4, four), (6, six)):
        readings = [advance(book[t : t + w]) for t in range(len(book) - w + 1)]
        silent = readings.count(None)
        skips = [
            t
            for t, (a, b) in enumerate(zip(readings, readings[1:]))
            if a is not None and b is not None and a + 1 != b
        ]
        if proof:
            assert not skips and not silent
        if readings[0] is not None and readings[-1] is not None:
            span = readings[-1] - readings[0]
            counts[f"w{w}_span"] += int(span == len(book) - w)
        counts[f"w{w}_certified"] += int(proof)
        counts[f"w{w}_silent"] += silent
        counts[f"w{w}_wrong_steps"] += len(skips)
        steps = [
            a is not None and b is not None for a, b in zip(readings, readings[1:])
        ]
        counts[f"w{w}_steps"] += sum(steps)
        counts[f"w{w}_unreadable_steps"] += len(steps) - sum(steps)
        if not proof:
            result[str(w)] = dict(start=readings[:5], skips=skips, silent=silent)
    for gain in (13, -6):
        w = [slow(*book[i : i + 5 : 2], gain=gain) for i in range(4)]
        counts[f"gain_{gain}_passing_parities"] += sum(
            a is not None and b == a + 1 for a, b in zip(w[:2], w[2:], strict=True)
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    digest = sha256(REFERENCE.read_bytes()).hexdigest()
    assert digest == "1ffb218c6877b35dd60648655722d49e1c806a2e623a2b831585a5435efc6112"
    original, held, extra = Counter(), Counter(), Counter()
    for entry in json.loads(REFERENCE.read_bytes())["runs"].values():
        rows = [[] for _ in range(20)]
        for edge, col in entry["sent"].items():
            sender, receiver = map(int, edge.split(","))
            rows[receiver].append((sender, col[0]))
        confirm_transport(rows)
    exceptions = {}
    for seed, h, book in old_books():
        outcome = inspect(book, original)
        if outcome:
            exceptions[f"archive-{seed}-{h}"] = outcome
    runs = {}
    screen = Screen(0)
    for seed in (*range(14130010, 14130022), *range(14130030, 14130042)):
        for reverse in (False, True):
            label = f"{seed}-" + ("reverse" if reverse else "ordinary")
            homes = fresh(seed, reverse)
            runs[label] = sha256(
                json.dumps(homes, separators=(",", ":")).encode()
            ).hexdigest()
            confirm_transport(
                [
                    zip(screen.across[h], book[0], strict=True)
                    for h, book in enumerate(homes)
                ]
            )
            for h, book in enumerate(homes):
                if seed >= 14130030:
                    check_late(book, extra)
                    continue
                outcome = inspect(book, held)
                if outcome:
                    exceptions[f"{label}-{h}"] = outcome
    return dict(
        reference=digest,
        archive=dict(original),
        fresh=dict(held),
        challenge=dict(extra),
        sha256=runs,
        exceptions=exceptions,
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
