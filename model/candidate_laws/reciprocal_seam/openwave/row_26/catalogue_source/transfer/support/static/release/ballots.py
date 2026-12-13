"""The exterior primary-service cone under the measured ballots."""

from functools import cache
from pathlib import Path
import json
from .. import read as r

HERE = Path(__file__).parent
FILE = HERE / "ballots.json"
INNER = {*r.MAIN, *dict(r.WORD)}
ROOTS = set(dict(r.WORD).values())
SUPPORT = INNER | ROOTS
FIRST = (2**64, 2**64)


def priority(b, x, y):
    return tuple(sorted((b[x][0], b[y][0]), reverse=True))


def cone(b):
    paths = []

    def extend(w, last):
        paths.append(w)
        i = w[-1]
        for j in b[i][1]:
            assert i in b[j][1]
            k = priority(b, i, j)
            if j not in SUPPORT and j not in w and k < last:
                extend(w + (j,), k)

    for root in sorted(ROOTS):
        extend((root,), FIRST)
    return paths


def archive(collider):
    raw = r.leak.halo.r
    get = raw.native(raw.ARCHIVE, collider.resolve() / "docs/LSS")
    groups = json.loads(r.leak.halo.PARENT.read_bytes())["faces"]
    target = {v for group in groups for face in group for v in face}
    ids = {get(raw.A)[0] - raw.BASE: raw.A}
    queue = list(ids)
    while not SUPPORT <= set(ids):
        x = queue.pop()
        for j in get(ids[x])[1]:
            y = get(j)[0] - raw.BASE
            if y in target and y not in ids:
                ids[y] = j
                queue.append(y)

    @cache
    def read(x):
        i = ids[x]
        key, n, _, rev, row, _ = get(i)
        assert key - raw.BASE == x
        order = int.from_bytes(bytes(row[14:22]), "little")
        links = []
        for k, j in enumerate(n):
            other, peers, _, back, peer, _ = get(j)
            y = other - raw.BASE
            assert ids.setdefault(y, j) == j
            s = rev[k]
            assert (peers[s], back[s]) == (i, k)
            if row[7] >> k & peer[7] >> s & 1:
                assert row[4 + k] >> 4 in (0, 1)
                links.append(y)
        return [order, links]

    b = {i: read(i) for i in sorted(SUPPORT)}

    def visit(path, last):
        x = path[-1]
        for y in b[x][1]:
            b[y] = read(y)
            k = priority(b, x, y)
            if y not in SUPPORT and y not in path and k < last:
                visit(path + (y,), k)

    for root in sorted(ROOTS):
        visit((root,), FIRST)
    assert len(set(x[0] for x in b.values())) == len(b)
    return b


if __name__ == "__main__":
    print(json.dumps(archive(Path("../large-defect-collider")), sort_keys=True))
