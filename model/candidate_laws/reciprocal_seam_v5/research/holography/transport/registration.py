"""One Level 202 primary experiment, two closed components of its terminal graph."""

from collections import Counter
from hashlib import sha256
import json

from .... import dynamics
from ....base.electric import CHARGE_THIRDS, LOADS
from ....base.release import layers
from ....openwave.row_04 import field_extra
from ....openwave.world import lens_archive as archive

PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
LENS = "3a9e3ea28adbb6106f6dcfe97fc8b82ec96a59e75db1bf72498cdff6cf8a9f4c"
PATH = (790, 796, 785, 1106, 1118)
FORK = PATH+(787,)
BASE = 1597150000

# Copy one binary answer. The idle control makes 30 settings in all.
MARKS = ((2, 1), (3, 0), (3, 2), (3, 3), (3, 4), (5, 1), (5, 3), (5, 4),
         (6, 2), (8, 3), (9, 2), (10, 2), (10, 3), (11, 4), (13, 2),
         (14, 1), (14, 3), (14, 4), (17, 4), (18, 0), (18, 1), (18, 2),
         (19, 2), (20, 1), (20, 2), (20, 3), (20, 4), (21, 0), (26, 3))


def registrations():
    if (archive.stream.PIN != PIN or archive.BASE != BASE
            or sha256(archive.DATA.read_bytes()).hexdigest() != LENS):
        raise ValueError("Check the Level 202 registration")
    return field_extra.registration()


def offers(rows, home):
    return {j: t for j, t in archive.links(rows[home]).items() if t}


def component(rows, homes):
    """Include every offer at the active homes and their walls, then all earlier dependencies."""
    active = set(homes)
    walls = set().union(*(offers(rows, x) for x in active))-active
    past = set()

    def include(x, before):
        for y, t in offers(rows, x).items():
            if before is not None and t >= before:
                continue
            edge = (t, min(x, y), max(x, y))
            if edge in past:
                continue
            if offers(rows, y).get(x) != t:
                raise ValueError("Missing opposite offer")
            past.add(edge)
            include(x, t)
            include(y, t)

    for x in active | walls:
        include(x, None)
    pairs = sorted(past)
    inside = [i for i, (_, x, y) in enumerate(pairs) if x in active and y in active]
    ends = [[homes.index(pairs[i][1]), homes.index(pairs[i][2])] for i in inside]
    return dict(homes=list(homes), walls=sorted(walls), inside=inside, edges=ends,
                layers=[list(g) for g in layers(ends)]), pairs


def experiment():
    rows = registrations()
    path, pairs = component(rows, PATH)
    fork, extra = component(rows, FORK)
    if pairs != extra:
        raise ValueError("Branches require different primary contacts")
    names = sorted({h for _, x, y in pairs for h in (x, y)})
    world = archive.ldc(rows)
    origins = {k-BASE: [t, s, p] for k, _, t, s, p in world["rows"]}
    return dict(base=BASE, manifest=PIN, seed=2026120202, attempts=65536, names=names,
                initial=[rows[h][4] for h in names],
                initial_loads=[bytes.fromhex(rows[h][3])[0] for h in names],
                terminal_loads=[bytes.fromhex(rows[h][3])[1] for h in names],
                contacts=[[names.index(x), names.index(y)] for _, x, y in pairs],
                probes=[origins[h] for h in FORK], marks=MARKS, path=path, fork=fork)


def enumerate_openings(data, case):
    """Propagate sharp primary weights, including every coin and expired owner."""
    pairs, initial = data["contacts"], data["initial"]
    last = {i: k for k, pair in enumerate(pairs) for i in pair}
    homes = [data["names"].index(h) for h in case["homes"]]
    walls = {data["names"].index(h) for h in case["walls"]}
    table = Counter({((), ()): 1})
    for k, (i, j) in enumerate(pairs):
        after = Counter()
        for (live, fields), n in table.items():
            previous = dict(live)
            a, b = previous.pop(i, initial[i]), previous.pop(j, initial[j])
            arms = dynamics.write(a, b)
            for arm in arms:
                next_live = previous.copy()
                for x, value in ((i, arm.left), (j, arm.right)):
                    if last[x] == k and ((x in walls and LOADS[value] != 2)
                                         or (x in homes and LOADS[value] != 1)):
                        break
                    if last[x] > k or x in homes:
                        next_live[x] = value
                else:
                    links = fields+(arm.flux,) if k in case["inside"] else fields
                    # Equal sharp weights on 1, 2 or 4 arms. Marginalize both
                    # collar outcomes of a strict comparison on this sharp copy.
                    after[tuple(sorted(next_live.items())), links] += n*(4//len(arms))
        table = after
    counts = Counter()
    for (live, fields), numerator in table.items():
        labels = tuple(dict(live)[x] for x in homes)
        counts[labels, fields] += numerator
    return counts, 4**len(pairs)


def opened_charges(labels):
    return tuple(CHARGE_THIRDS[label] for label in labels)


if __name__ == "__main__":
    print(json.dumps(experiment()))
