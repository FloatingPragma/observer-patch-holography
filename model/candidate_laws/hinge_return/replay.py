"""Exact local executions, counterfactual controls and independent integer replay."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from random import Random

import numpy as np

from ..hinge import law
from ..hinge.local_protocol import LocalProtocol
from ..hinge.screen import Screen
from .kernel import ReturnProtocol
from .read import audit, echoes, first

SEED = 14130140
LENGTH = 8


def reversed_rank(screen):
    return np.arange(screen.n_corners)[::-1]


def shuffled(p, seed):
    tasks = [(p.commit, (c,)) for c in range(p.screen.n_corners)]
    tasks.extend((p.send, (h,)) for h in range(p.screen.n_homes))
    tasks.extend((p.deliver, (h, k)) for h, k in np.ndindex(p.screen.n_homes, 3))
    rng = Random(seed)
    while True:
        rng.shuffle(tasks)
        changed = False
        for service, args in tasks:
            changed |= service(*args)
        if not changed:
            return


def execute(s, op, root=0, rank=None, shuffle=None, control=False, length=LENGTH):
    cls = LocalProtocol if control else ReturnProtocol
    p = cls(s, op, length, root=root, rank=rank)
    if shuffle is None:
        p.run()
    else:
        shuffled(p, shuffle)
    result = np.array(
        [[lane.arrivals for lane in inbox] for inbox in p.inbox], dtype=object
    )
    assert result.shape == (s.n_homes, 3, length)
    result = result.transpose(2, 0, 1)
    if control:
        for i, words in enumerate(result, 1):
            words[:] = words * Q(1, 3**i)
    return result


def independent(s, op, root, rank, book):
    """A second implementation. Integer numerators with denominator 30**t."""
    signs, _, counts = law.settle(s, op, root=root, rank=rank)
    x = law.start(s, counts).astype(object)
    memory = np.zeros(s.n_homes, dtype=object)
    for t, measured in enumerate(book, 1):
        share = (60 // counts).astype(object) * (x.sum(axis=1) + (counts - 3) * memory)
        out = signs * (share[:, None] - 30 * x)
        memory = share - 30 * memory
        y = np.empty_like(x)
        y[s.across, s.back] = out
        assert np.array_equal(y, measured * 30**t)
        x = y


def toggle(s, op, h, slots):
    result = op.copy()
    for k in slots:
        result[h, k] *= -1
        result[s.across[h, k], s.back[h, k]] *= -1
    return result


def digest(book):
    values = [str(x) for x in book.ravel()]
    return sha256(json.dumps(values, separators=(",", ":")).encode()).hexdigest()


def controlled():
    s = Screen(0)
    start = execute(s, law.opening(s, SEED))
    blank = -np.sign(start[0]).astype(np.int8)
    assert np.array_equal(execute(s, blank), execute(s, blank, control=True))
    h, k = 0, 1
    assert tuple(s.across[h]) == (1, 5, 2)
    z = int(s.across[h, k])
    output = {}
    for mask in range(4):
        op = toggle(
            s, blank, h, [side for i, side in enumerate((0, 2)) if mask >> i & 1]
        )
        for tail in (False, True):
            base = toggle(s, op, z, [0]) if tail else op
            probe = toggle(s, base, z, range(3))
            original = execute(s, base)
            changed = execute(s, probe)
            independent(s, base, 0, None, original)
            independent(s, probe, 0, None, changed)
            early, extra, late, clean = echoes(s, original, changed, h, k)
            q, _ = first(s, original, h)
            assert q == 3 + mask.bit_count()
            assert extra == (Q(3, 2) if tail else 0)
            p = 1 + early[k]
            assert p == Q(2, q)
            assert early == (p, p - 1, p)
            assert clean == (2 * p - 3 * p * p,) * 3
            assert 1 - sum(v * v for v in early) == clean[0]
            if tail:
                assert all(a != b for a, b in zip(late, clean, strict=True))
            if not tail:
                control = execute(s, base, control=True)
                alter = execute(s, probe, control=True)
                hinge = echoes(s, control, alter, h, k)
                assert hinge[0] == (Q(2, 3), Q(-1, 3), Q(2, 3))
                assert hinge[3] == (0, 0, 0)
            output[f"{mask}-{int(tail)}"] = dict(
                original=digest(original),
                probe=digest(changed),
                prompt=list(map(str, early)),
                input_tail=str(extra),
                raw=list(map(str, late)),
                isolated=str(clean[0]),
            )
    return dict(initial=digest(start), responses=output)


def held(level):
    s = Screen(level)
    op = law.opening(s, SEED + 1)
    rank = reversed_rank(s)
    book = execute(s, op, 7, rank)
    independent(s, op, 7, rank, book)
    assert np.array_equal(book, execute(s, op, 7, rank, SEED + level + 2))
    rows = Counter()
    for h in range(s.n_homes):
        q, results, control = audit(s, book, h)
        rows[f"count_{q}"] += 1
        rows["predicted"] += len(results)
        rows["wrong"] += results.count(False)
        rows["memoryless_wrong"] += control.count(False)
        assert all(results)
    return dict(counts=dict(rows), sha256=digest(book))


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return dict(
        controlled=controlled(), held={str(level): held(level) for level in range(3)}
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
