"""Fresh Collider columns, clock placements and the age distribution at a tick."""

import json
import os
from pathlib import Path
import subprocess

import numpy as np

from .... import records, replay
from ....dimer import guides
from ... import ticks

HERE = Path(__file__).parent
CLOCK = {
    # Seat on the guide, followed by DBACXZHY on enrolled unused homes.
    202: (5, 1597151141, 1597151143, 1597151140, 1597150808,
          1597150832, 1597150788, 1597150791, 1597150789),
    4: (0, 2560, 2563, 2561, 3586, 3598, 3599, 3597, 3594),
}
# Number of count pairs in the bank, lead comparisons for D, requested tick.
WINDOWS = {202: (40, 28, 1), 4: (160, 0, 3)}


def enrollment(guide):
    start, *branch = CLOCK[guide.level]
    assert len(set(branch)) == 8 and set(branch).isdisjoint(guide.homes)
    visits = [guide.homes[start], *branch]
    edges = list(zip(visits, branch))
    if guide.level == 4:
        graph, rank = guides.velocity.sphere(4)
        assert all(graph.has_edge(*e) for e in edges)
        ranks = [rank[frozenset(e)] for e in edges]
    else:
        route = guides.route
        graph, _ = route.enrolled(route.field_extra.registration())
        base = route.lens.BASE
        ranks = [graph.edges[i-base, j-base]["rank"] for i, j in edges]
    return dict(homes=visits, ranks=list(map(int, ranks)))


def collider():
    root = os.environ.get("OPH_LDC_ROOT", replay.HERE.parents[6] / "large-defect-collider")
    data = json.loads(subprocess.check_output(
        ["node", replay.HERE / "collider.mjs", root, "clock"]))
    assert data["charges"] == [0, 1, 1, 1, 0, -3, -3]
    table = [[f, a, b, *(round(x*replay.UNIT) for x in z)] for f, a, b, *z in data["table"]]
    return dict(commit=replay.VERSION, unit=replay.UNIT, table=table)


def oscillators():
    source = json.loads((HERE / "columns.json").read_bytes())
    assert source["commit"] == replay.VERSION and source["unit"] == replay.UNIT
    table = {(e, a, b): np.array([complex(x, y), complex(z, w)])/replay.UNIT
             for e, a, b, x, y, z, w in source["table"]}
    for f in range(0, -85, -1):
        m = np.stack((table[f, 1, 4], table[f-1, 4, 1][::-1]), axis=1)
        w = table[f-1, 4, 4][0]/table[f, 4, 4][0]
        # Use the exact idle phase on long calibration repeats.
        omega = (1-2*f)/108
        assert abs(w-np.exp(-1j*omega)) < 3e-14
        yield m, omega


def increment():
    # Index by half duration. Each round has odd length on word 01 and
    # even length on word 0001011. The two rounds use the same word.
    p = np.zeros((4, 41))
    for word in ("01", "0001011"):
        rows = list(ticks.visits(word, 0))
        for a, first, bit, n in rows:
            for b, second, other, m in rows:
                assert not (n+m) % 2
                j = 1+bit-other if first == second else 3
                p[j, (n+m)//2] += a*b/2
    assert abs(p.sum()-1) < 1e-12
    return p


def dates(level):
    """First passage by duration and residual tally. Renew only on actual ticks."""
    size, lead, k = WINDOWS[level]
    cap = size+lead//2
    mass = increment()
    active = [np.ones(1)]
    hit = np.zeros(cap+1)
    for step in range(1, cap//23+1):
        after = [np.zeros(cap+1) for _ in range(2*step+1)]
        for j, state in enumerate(active):
            disagree = np.convolve(state, mass[3])[:cap+1]
            hit[:len(disagree)] += disagree
            for t in range(3):
                result = np.convolve(state, mass[t])[:cap+1]
                after[j+t][:len(result)] += result
        hit += after[step]
        after[step] *= 0
        active = after
    law = hit
    for _ in range(1, k):
        law = np.convolve(law, hit)[:cap+1]
    assert not np.any(law[:lead//2+1])
    return law[lead//2+1:]


if __name__ == "__main__":
    records.save("source_time/motion/simultaneous/columns.json", collider())
