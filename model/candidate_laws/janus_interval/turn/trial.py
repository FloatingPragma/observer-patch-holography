"""Separate the physical preparation, the local reader and the comparison audit."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from .. import reader as angular
from ..law import signed
from ..tail import passive
from . import reading, rule

RECORD = Path(__file__).with_name("results.json")


def actions(log):
    """Use only the author's earlier product and its three direct reports."""
    history = []
    counts = []
    for old, update in zip(log, log[1:-1]):
        now = [bit(old.reply) ^ bit(w) for _, w in update.received]
        if not history:
            history = [now]*3
        a, b, c = history[-3:]
        counts.append(sum(v ^ (i != j and j != k)
                          for i, j, k, v in zip(a, b, c, now, strict=True)))
        history.append(now)
    return counts


def matched(run):
    survivors = {}
    stats = Counter()
    for seed in range(14880000, 14880024):
        reference = None
        for label, x, mode in (("empty", 0, "full"), ("mark", 1, "full"),
                               ("still", 1, "still"), ("parity", 1, "parity")):
            books = run(seed, x, mode)
            requests = [[tuple(p.q for p in e.reply) for e in log[:-1]] for log in books]
            if reference is None:
                reference = requests
            assert requests == reference
            for h in (40, 48):
                y, angles = reading.readings([e.reply for e in books[h][:-1]])
                assert not any(y)
                assert actions(books[h]) == [0]*5 + [2*x]*6
                key = f"{label}_{h}"
                remaining = survivors.setdefault(key, set(range(5)))
                for a, p, q in angles[5:]:
                    options = reading.possible(a, p, q)
                    remaining.intersection_update(options)
                    stats[key] += 0 not in options
    return dict(possible={k: sorted(v) for k, v in survivors.items()}, exclude_still=stats)


def inspect(books, home, predicted, stats, moments):
    log = books[home]
    for m, old, reply, candidates in zip(actions(log), log[:-2], log[1:-1], predicted, strict=True):
        a, p = map(signed, old.reply[1:])
        u = signed(reply.reply[0])
        possible = reading.possible(a, p, u)
        assert all(m in options for options in candidates)
        stats["events"] += 1
        stats["incompatible"] += m not in possible
        stats["still"] += 0 not in possible
        stats["parity"] += m % 2 not in possible
        if all(len(options) == 1 for options in candidates):
            stats["joint"] += 1
            stats["joint_still"] += 0 not in possible
            stats["joint_parity"] += m % 2 not in possible
        moments["incoming"][angular.angle(a, p)] += 1
        for j, v in enumerate((a, p, rule.turn(a, p, 1))):
            moments[f"{m}_{j}"][angular.angle(v, u)] += 1


def panel(run, seed, near, moments, stats):
    origin = run(seed)
    # The preparer has home 0's complete collection of opening words.
    x = sum(bit(w) << i for e in origin[0] for i, w in e.new)
    groups = passive.DIRECT[1]
    samples = [reading.receive(origin, group) for group in groups]
    assert not samples[0].keys() & samples[1].keys()
    readers = [reading.Reader(near, sample) for sample in samples]
    sizes = [[], []]
    for step in range(8):
        if step:
            books = run(seed+step, x)
            samples = [reading.receive(books, group) for group in groups]
        for j, current in enumerate(readers):
            current.narrow(samples[j])
            if step in (0, 1, 3, 7):
                sizes[j].append(len(current.options))
    outside = sorted(set(range(80)) - readers[0].visible - readers[1].visible)
    predicted = {h: list(zip(*(r.predictions(h) for r in readers), strict=True)) for h in outside}
    full = (1 << 80) - 1
    for extra in range(8, 12):
        books = run(seed+extra, x ^ (full if extra % 2 else 0))
        for h in outside:
            inspect(books, h, predicted[h], stats, moments)

    # Audit only after scoring. List the lifts even exact turn counts cannot separate.
    indistinguishable = []
    for current in readers:
        truth = {h: actions(origin[h])[:9] for h in current.visible}
        assert (x ^ (full if x & 1 else 0)) in current.options
        # Check all lifts again, independently of any verdict filtering.
        same = 0
        for lift in reading.lifts(near, sum(v << i for i, v in enumerate(current.rows[1]))):
            for h, counts in truth.items():
                pattern = reading.edge(lift, h, near[h])
                if any((pattern ^ m).bit_count() != n
                       for n, m in zip(counts, current.masks[h][:9], strict=True)):
                    break
            else:
                same += 1
        indistinguishable.append(same)
    return dict(seed=seed, sizes=sizes, exact=indistinguishable)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    total = 0

    def run(seed, launch=None, mode="full"):
        nonlocal total
        books = rule.settle(1, seed, launch, mode)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        total += 1
        return books

    arms = matched(run)
    stats = Counter()
    moments = {"incoming": Counter(), **{f"{n}_{j}": Counter() for n in range(4) for j in range(3)}}
    panels = [panel(run, 14881000+100*i, near, moments, stats) for i in range(8)]
    return dict(arms=arms, panels=panels, stats=stats, moments=moments, count=total,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
