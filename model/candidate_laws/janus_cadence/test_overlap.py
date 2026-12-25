"""Check the rate obstruction with and without a contact law."""

from collections import Counter

from . import overlap
from .readings import masks, neighbours


def test_twelve_readers():
    turns, stabilizer, reps = overlap.atlas()
    assert (len(turns), len(stabilizer)) == (60, 5)
    home_orbits = {frozenset(p[i] for p in turns) for i in range(80)}
    assert sorted(map(len, home_orbits)) == [20, 60]
    masks_by_ring = {masks(i)[0] for i in reps}
    ring_orbits = {
        frozenset(overlap.permute(v, p) for p in stabilizer) for v in masks_by_ring
    }
    assert sorted(map(len, ring_orbits)) == [1, 1, 5, 5]
    assert {sum(v >> i & 1 for v in masks_by_ring) for i in range(80)} == {0, 2}
    assert sorted(reps) == [0, 1, 2, 5, 10, 13, 21, 26, 33, 42, 49, 58]
    assert overlap.invariant_modes(turns) == [0]
    assert len(overlap.invariant_modes(stabilizer)) == 256
    assert overlap.census() == {(16, 1): 180, (12, 1): 60, (6, 1): 15}
    v = [masks(i)[0] for i in reps]
    assert overlap.rank(v) == overlap.rank([overlap.lap(m) for m in v]) == 11
    assert overlap.combine(v, 4095) == 0
    assert overlap.pairs(v[0]) == tuple(masks(i)[:2] for i in reps)


def test_odd_turns_generate():
    turns = {tuple(p[i] for i in range(80)) for p in overlap.atlas()[0]}
    identity = tuple(range(80))
    odd = {p for p in turns if all(p[p[p[i]]] == i for i in identity)}
    reached = {identity}
    pending = [identity]
    while pending:
        p = pending.pop()
        for q in odd:
            result = tuple(p[i] for i in q)
            if result not in reached:
                pending.append(result)
                reached.add(result)
    assert reached == turns


def test_all_assignments():
    loss = overlap.penalties()
    assert sum(loss.values()) == 4096
    assert loss[0, 0] == loss[12, 0] == 1
    assert loss[1, 2] == loss[11, 2] == 12
    assert loss[6, 8] == 924
    assert min(k for (n, k) in loss if 0 < n < 12) == 2


def test_local_conflict():
    # A finite change from a single launch must vanish outside its reach.
    # A linear combination of readings vanishes on that reach, while the
    # desired change has odd parity. No linearity of the rule is used.
    near = neighbours(1)
    first = masks(0)
    conflicts = Counter()
    for h in overlap.atlas()[2]:
        if not h:
            continue
        others = masks(h)
        counts = []
        for radius in (1, 2):
            failed = 0
            for source, row in enumerate(near):
                reach = {source, *row}
                if radius == 2:
                    reach.update(k for j in row for k in near[j])
                local = sum(1 << j for j in reach)
                target = sum(
                    ((overlap.lap(m) >> source) & 1) << i for i, m in enumerate(first)
                )
                blocked = any(
                    (rel & target).bit_count() % 2
                    for rel in overlap.dependencies(
                        (i, m & local) for i, m in enumerate(first + others)
                    )
                )
                failed += blocked
            counts.append(failed)
        conflicts[tuple(counts)] += 1
    assert conflicts == {(8, 2): 5, (6, 0): 5, (0, 0): 1}
