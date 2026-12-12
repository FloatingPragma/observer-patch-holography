"""An untouched strict source and two-contact zero-cost storage on Level 202 replicas."""

from collections import Counter, deque
from hashlib import sha256
import json
from pathlib import Path
import sys

from . import charged_edge as edge
from . import frame_arms as arms
from . import frame_camera as cam

# Gateway indices starting at the charged former vacancy. Use every 4m-link prefix.
GUIDES = {
    "row9": ("2222110011001000011212000100010000011010222110112212221101100001",
             (1569296119, 1569296116)),
    "face": ("10210000110001201022102221022102102211000010", (1597173417, 1597173422)),
}


def cuts(m):
    """Controller setting, directed away from the charged end."""
    return (-3, 2, -3)+(-2, 0, -1, -3)*(m-1)+(0,)


def route(nodes, source, accept, frozen, blocked=()):
    """Shortest enrolled path within the camera guard ring, in fixed slot order."""
    parent = dict.fromkeys((*frozen, source))
    queue = deque([source])
    while queue:
        i = queue.popleft()
        if accept(i):
            path = []
            while i is not None:
                path.append(i)
                i = parent[i]
            return tuple(reversed(path))
        row = nodes[i]
        for _, u in cam.contacts(row):
            j = row[4][u]
            if j not in parent and j in nodes and nodes[j][1] < 82 and (i, j) not in blocked:
                queue.append(j)
                parent[j] = i
    raise ValueError("No enrolled route inside this camera")


def negative(row):
    """Distinguish a retained negative charge from a strict service."""
    events = cam.contacts(row)
    strict = [s for _, s in events if row[6][s] >> 4 == 1]
    if row[8][6] != -3:
        raise ValueError("Missing negative charge")
    if not strict:
        load = cam.end_load(row)
        if (row[8][5] != -3 or load not in (1, 2)
                or any(row[6][s] & 3 != load or row[8][s] for _, s in events)):
            raise ValueError("Incorrect initial negative stock")
        return "initial_lower" if load == 1 else "initial_double"
    s, = strict
    if (cam.end_load(row) != 1 or (row[6][s], row[8][5], row[8][s])
            not in ((24, 0, -3), (18, -3, 0))):
        raise ValueError("Incorrect strict lower")
    return "strict_vacancy" if row[6][s] == 24 else "strict_double"


def meter(nodes, word, field, swaps, path, clock, footprints):
    """Include all incident electric registers and check reciprocal copies."""
    providers = Counter()
    edges = {}
    owners = set(word) | set(clock)
    for i in owners:
        row = nodes[i]
        prior = settled = 0
        if row[8][6] == -3:
            providers[negative(row)] += 1
        for rank, s in cam.contacts(row):
            j, t = row[4][s], row[5][s]
            peer, m, old = nodes[j], row[6][s], row[8][s]
            mirror = (m & 240) | (m & 3) << 2 | (m >> 2 & 3)
            back = peer[4][t], peer[5][t], peer[6][t], peer[7][t], peer[8][t]
            if back != (i, s, mirror, rank, -old):
                raise ValueError("Reciprocal mismatch")
            key = tuple(sorted((i, j)))
            edges[key] = old**2
            prior += old
            settled += cam.signed(field, i, j) if key in field else old
        final = edge.source.Q[word[i]] if i in word else 0
        if prior != row[8][6]-row[8][5] or settled != final-row[8][5]:
            raise ValueError("Wrong divergence on a camera stock")
    if not field.keys() <= edges.keys():
        raise ValueError("Unenrolled seam")
    initial = total = sum(edges.values())
    phase = 0
    for _, _, change in swaps:
        total += change
        phase += total
    if total != sum(field[e]**2 if e in field else v for e, v in edges.items()):
        raise ValueError("Unpaid electric energy")
    if footprints is not None:
        release = frozenset(tuple(sorted(e)) for e in zip(path, path[1:]))
        footprints[len(path)] = (frozenset(owners), frozenset(edges), release,
                                 frozenset([tuple(sorted(clock))]))
    return dict(negative=dict(providers), owners=len(owners), incident=len(edges),
                swaps=len(swaps), start36=initial, work36=total-initial, phase108=phase,
                bookings_sha256=sha256(json.dumps(swaps).encode()).hexdigest())


def costs(word, field, path, store):
    """Two swaps park, two undo. Check all sharp locations against that blank."""
    w, f = word.copy(), field.copy()
    steps = (store, (path[0], store[0]))
    work = [arms.book(w, f, *e) for e in steps]
    if any(w[i] for i in path) or [w[i] for i in store] != [5, 5]:
        raise ValueError("The charged path did not empty")
    work.extend(arms.book(w, f, *e) for e in reversed(steps))
    if work != [-9, 9, -9, 9] or (w, f) != (word, field):
        raise ValueError("Nonzero offset or different returning stock")
    out = [0]
    for i, j in zip(path, path[1:]):
        change = arms.book(w, f, i, j)
        if change % 3 or w[j] != 5:
            raise ValueError("Incorrect sharp activation")
        out.append(out[-1]+change//3)
    return tuple(out)


def device(nodes, path, store, clock, footprints=None):
    """One camera prefix with the lower held fixed during all loading operations."""
    m = (len(path)-1)//4
    owners = set(path+store)
    a, (x, y) = path[0], store
    if (len(path) != 4*m+1 or not 1 <= m <= 16 or len(owners) != len(path)+2
            or owners.intersection(clock)):
        raise ValueError("Not a disjoint guide and reference")

    def stock(i):
        return cam.options(cam.end_load(nodes[i]), nodes[i][8][6])[0]

    def original(i, j):
        return nodes[i][8][nodes[i][4].index(j)]

    rail = list(zip(path, path[1:]))
    word = {i: stock(i) for i in owners}
    origins = {i: i for i in owners}
    field = {(i, j): original(i, j) for i, j in map(sorted, rail+[(a, x), store])}
    if (word[a], word[path[1]], cam.signed(field, *rail[0]), cam.signed(field, *rail[1])) != (5, 4, -3, 0):
        raise ValueError("Missing sharp source")
    swaps = []

    def book(i, j):
        if a in (i, j):
            raise ValueError("The controller touched the strict source")
        word.setdefault(i, stock(i))
        word.setdefault(j, stock(j))
        origins[i], origins[j] = origins.get(j, j), origins.get(i, i)
        u, v = sorted((i, j))
        field.setdefault((u, v), original(u, v))
        swaps.append([i, j, arms.book(word, field, i, j)])

    frozen = {a, x, *clock}

    def bring(i, label, blocked=()):
        if word[i] != label:
            def donor(j):
                return j not in owners and word.get(j, stock(j)) == label

            for u, v in edge.source.transpose(route(nodes, i, donor, frozen, blocked)):
                book(u, v)

    bring(y, 0)
    if word[x] == 0:
        bring(y, 5)
        book(y, x)
    frozen.add(y)
    if (word[x], word[y], cam.signed(field, a, x), cam.signed(field, x, y)) != (5, 0, 0, -3):
        raise ValueError("No matching storage")
    blocked = set(rail) | {(j, i) for i, j in rail}
    for i in path[1:]:
        bring(i, 0, blocked)
    if [word[i] for i in path] != [5]+[0]*(len(path)-1):
        raise ValueError("Incorrect initial mobile stock")

    control = costs(word, field, path, store)
    if control[:4] != (0, -3, 0, 3):
        raise ValueError("The no-winding negative witness needs the measured entrance costs")
    control_work = sum(step[2] for step in swaps)
    bare = origins.copy()
    # Fix one cut at a time. Return routes may cross only later guide cuts.
    blocked = set()
    for (i, j), target in zip(rail[1:], cuts(m)[1:], strict=True):
        blocked.update(((i, j), (j, i)))
        change = target-cam.signed(field, i, j)
        if change:
            side = route(nodes, i, lambda v: v == j, frozen, blocked)
            supply = route(nodes, i, lambda v: word.get(v, stock(v)) == 1, frozen)
            cam.loop(book, side, supply, change)
    if set(origins.values()) != word.keys() or any(
        src != bare.get(i, i) or word[i] != stock(src) for i, src in origins.items()
    ):
        raise ValueError("A winding changed material")
    if tuple(cam.signed(field, i, j) for i, j in rail) != cuts(m):
        raise ValueError("Incorrect integer cuts")
    measured = costs(word, field, path, store)
    if measured != edge.costs(m):
        raise ValueError("Different charging spectrum")
    result = meter(nodes, word, field, swaps, path, clock, footprints)
    if negative(nodes[origins[a]]) != "strict_vacancy" or stock(origins[x]) != 5:
        raise ValueError("Unsupported source or reference")
    return dict(result, store_provider=negative(nodes[origins[x]]), end=path[-1],
                neutral=cam.hand(nodes, clock, set(word)), mobile=origins[a], parked=origins[x],
                control_work36=control_work,
                control12=control, measured12=measured)


def replay(folder, name, footprints=None):
    nodes = cam.camera(folder, name)
    slots, store = GUIDES[name]
    path = (cam.SITES[name][1],)
    for slot in slots:
        path += (nodes[path[-1]][4][int(slot)],)
    if path[1] != cam.SITES[name][0]:
        raise ValueError("Wrong strict partner")
    return {n: device(nodes, path[:n], store, cam.HANDS[name], footprints)
            for n in range(5, len(path)+1, 4)}


if __name__ == "__main__":
    print(json.dumps({name: replay(Path(sys.argv[1]), name) for name in GUIDES}))
