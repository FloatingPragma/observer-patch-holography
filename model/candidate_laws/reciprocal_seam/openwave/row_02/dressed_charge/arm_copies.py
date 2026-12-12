"""Disjoint Level 4 copies of the nine-site zero-field upper preparation."""

from functools import cache

import numpy as np

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from . import native_arm as arm

# Mobile path, fixed branches and an enrolled spare route from the first site.
# The spare route is outside the loading comparison.
COPIES = (
    (arm.fixed.END_PATH, ((57, 62, 50), *arm.fixed.END_BRANCHES[1:]), (13, 5, 7)),
    ((154, 177, 188, 191, 190, 185, 187, 184, 136),
     ((157, 149, 151), (179, 176, 132, 328), (182, 183, 181), (189,),
      (178, 133, 141), (138,), (186, 165, 173), (164, 167, 166, 1561), (1540, 1584)),
     (155, 153, 158)),
    ((663, 661, 694, 695, 693, 682, 685, 687, 686),
     ((660, 744, 747), (669, 666, 667, 665), (700, 703, 702), (692,),
      (701, 698, 699), (683,), (677, 679, 676), (684, 678, 2329, 2334), (674, 721)),
     (662, 668, 671)),
)


def replay(path, arms):
    """Relabel the booked interventions and replay each write and field turn."""
    ref, sides = arm.source(True)
    rename = dict(zip(ref+sum(sides, ()), path+sum(arms, ()), strict=True))
    edges, _, original, _, _ = arm.plan(True)
    active = arm.fixed.links(path, arms)
    if active != tuple((rename[i], rename[j]) for i, j in edges):
        raise ValueError("The branch order or length changed")
    initial = {rename[i]: label for i, label in original.items()}
    a, b = path[:2]
    pair = arm.launches(True)
    for t in repair_terms(initial[a], initial[b], 0):
        trial = pair[int(t.right == arm.L)]
        word = initial.copy()
        meter = ElectricField(active)
        for n, (record, square) in enumerate(trial.steps):
            if record:
                x, y, before, after = record
                i, j = rename[x], rename[y]
                write = t if not n else swap_term(word[i], word[j], meter.read(i, j))
                if (write.prior_flux, write.flux) != (before, after):
                    raise ValueError("A copied comparison changed the transferred charge")
                meter.apply_term(i, j, write)
                word[i], word[j] = write.left, write.right
            meter.step()
            if sum(int(meter.read(*e))**2 for e in active) != square:
                raise ValueError("A copied comparison changed the accumulated electric phase")
        if (word != {rename[i]: label for i, label in trial.labels.items()}
                or any(meter.read(rename[i], rename[j]) != f for (i, j), f in trial.flux.items())
                or meter.divergence() != {i: CHARGE_THIRDS[word[i]]-CHARGE_THIRDS[initial[i]]
                                          for i in initial}):
            raise ValueError("The copied launch has different terminal records")


@cache
def verify():
    """Check both original strict records, nonintersecting apertures and stores."""
    w = arm.fixed.archive()
    peers, enrolled = w["peers"], w["enrolled"]
    with np.load(arm.fixed.fork.JOURNAL, allow_pickle=False) as journal:
        rows, electric = journal["primary_rows"], journal["electric"]
    previous = set()
    for path, arms, spare in COPIES:
        arm.fixed.shutters(path, arms)
        a, b = path[:2]
        s = int(np.flatnonzero(peers[a] == b).item())
        slots = [s, int(w["back"][a, s])]
        np.testing.assert_array_equal(rows[[a, b], :2], [[2, 1], [0, 1]])
        np.testing.assert_array_equal(rows[[a, b], 4+np.array(slots)] >> 4, [1, 1])
        np.testing.assert_array_equal(electric[[a, b], 5:7], [[-3, -3], [0, 0]])
        np.testing.assert_array_equal(electric[[a, b], slots], [0, 0])
        owners = set(path+sum(arms, ())+spare)
        if len(owners) != 36 or previous & owners:
            raise ValueError("A source or spare address is reused")
        if any(previous.intersection(peers[i, enrolled[i]]) for i in owners):
            raise ValueError("An enrolled contact joins two copies")
        for i, j in zip((a, *spare[:-1]), spare, strict=True):
            if j not in peers[i, enrolled[i]]:
                raise ValueError("A spare connection is not enrolled")
        replay(path, arms)
        previous.update(owners)
    return COPIES
