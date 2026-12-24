"""Select a sign weight using the balance of a different visible comparison.

No call to memory.chance in the selection. The complete two-branch tree uses
the published integer update. Duplicate subtrees have the same mathematical
certificate. This is a finite proof by enumeration, not trial acquisition.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import json

from . import memory, pooling
from .signed_service import block


def programs():
    trials = set()
    for t in range(4):
        seq = ()
        for cmd in block(t):
            if cmd.reset and seq:
                trials.add(seq)
                seq = ()
            seq += (cmd.query(),)
        trials.add(seq)
    return trials


def choose(counts, a, plus, minus):
    """Find the shortest witness, preferring comparisons on disjoint cells."""
    identity = "I" * len(a)
    if not plus or not minus:
        return F(bool(plus)), "support", None
    if len(counts) == 1 and identity in counts:
        return F(1, 2), "blank", None

    def priority(q):
        touches = any(i != "I" and j != "I" for i, j in zip(q, a))
        return touches, len(q) - q.count("I"), q

    for q in sorted(set(plus) | set(minus), key=priority):
        if q == a or q == identity or not memory.compatible(q, a):
            continue
        x = memory.reading(counts, q)
        y = memory.reading(plus, q)
        z = memory.reading(minus, q)
        if y != z:
            kind = "overlap" if priority(q)[0] else "disjoint"
            return (x - z) / (y - z), kind, q
    raise ValueError("The requested test has no separating witness")


def certificate():
    cases = Counter()
    sizes = Counter()
    smallest = {}
    probabilities = set()
    examples = {}
    poles = 0
    labels = {}
    unconstrained = Counter()
    retained_fair = 0
    exceptions = set()

    @cache
    def visit(state, remaining):
        nonlocal poles, retained_fair
        if not remaining:
            return 1, 0
        counts = dict(state)
        a = remaining[0]
        plus, minus = [memory.check(counts, a, w) for w in (1, -1)]
        # Work backwards. Labels are exact interned trees, with the two
        # signs unordered. There is no probability attached to this node yet.
        children = [
            visit(tuple(sorted(branch.items())), remaining[1:]) if branch else (0, None)
            for branch in (plus, minus)
        ]
        free = not counts.get(a, 0) and children[0][1] == children[1][1]
        if free:
            selected = F(1, 2)
        # Also audit the stronger set of comparison constraints independently.
        p, kind, q = choose(counts, a, plus, minus)
        if free:
            assert p == selected
            unconstrained[kind] += 1
        elif p == F(1, 2):
            assert kind != "blank"
            exceptions.add(remaining)
            retained_fair += 1
        else:
            assert kind != "blank"
        weight = len(a) - a.count("I")
        key = ("sharp" if weight == 1 else "weak") + "_" + kind
        cases[key] += 1
        if kind == "blank":
            assert len(remaining) in (8, 11, 13) and weight == 1
        if kind == "support":
            assert weight == 1
        if q:
            y, z = memory.reading(plus, q), memory.reading(minus, q)
            x = memory.reading(counts, q)
            assert p * y + (1 - p) * z == x
            assert q != a and q.strip("I") and memory.compatible(q, a)
            smallest[key] = min(smallest.get(key, F(2)), abs(y - z))
            sizes[len(q) - q.count("I")] += 1
            if kind == "overlap":
                aq, _ = memory.product(a, q)
                poles += int(abs(memory.reading(counts, aq)) == 1)
            if p not in (0, F(1, 2), 1):
                examples.setdefault(key, [a, q, str(x), str(y), str(z), str(p)])
        assert 0 <= p <= 1
        assert p == pooling.fraction(counts, a)
        assert p == memory.chance(counts, a)
        probabilities.add((weight, str(p)))
        signature = []
        for (leaves, child), mass in zip(children, (p, 1 - p)):
            assert bool(leaves) == bool(mass)
            if leaves:
                signature.append((mass, child))
        label = labels.setdefault(tuple(sorted(signature)), len(labels) + 1)
        return sum(c[0] for c in children), label

    trials = programs()
    for first, second in ((pooling.HELPER, pooling.CONTACT),
                          (pooling.CONTACT, pooling.HELPER)):
        assert pooling.PREP + (first, second, "XIIII", "IZIII") in trials
    paths = sum(visit(tuple(memory.blank(5).items()), seq)[0] for seq in sorted(trials))
    return dict(
        programs=len(trials),
        paths=paths,
        classes=sum(cases.values()),
        witnesses=dict(cases),
        widths=dict(sizes),
        redundant_monitors=poles,
        min_gap={k: str(v) for k, v in smallest.items()},
        nonfair_examples=examples,
        distinct_rates=len(probabilities),
        numerical_rates=len({p for _, p in probabilities}),
        unconstrained_by_witness=dict(unconstrained),
        retained_fair=retained_fair,
        retained_fair_suffixes=sorted(exceptions),
        helper_calibration=list(map(str, pooling.calibration())),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    print(json.dumps(certificate(), sort_keys=True, indent=2))
