"""Identify the 39 faces across the boundary. Do not close the next ring."""

import json
from pathlib import Path

from .. import rings as r

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "rings.json"
HALO = HERE / "halo.json"


def archive(g, collider):
    get = r.native(r.ARCHIVE, collider.resolve() / "docs/LSS")
    target = {v for group in g["faces"] for face in group for v in face}
    index = {get(r.A)[0] - r.BASE: r.A}
    pending = [r.A]
    while pending:
        i = pending.pop()
        for j in get(i)[1]:
            key = get(j)[0] - r.BASE
            if key in target and key not in index:
                pending.append(j)
                index[key] = j
    assert set(index) == target
    boundary = {}
    for x in sorted(target):
        for slot, j in enumerate(get(index[x])[1]):
            boundary[x, get(j)[0] - r.BASE] = (index[x], slot)
    dirs = {
        (x, y)
        for group in g["faces"]
        for face in group
        for x, y in zip(face, face[1:] + face[:1], strict=True)
    }
    need = {boundary[y, x] for x, y in dirs if (y, x) not in dirs}
    seen = set()
    missing = set()
    groups = []
    for root in sorted(need):
        if root in seen:
            continue
        todo = [root]
        group = []
        while todo:
            dart = origin = todo.pop()
            if dart in seen:
                continue
            face = []
            while True:
                assert dart not in seen
                seen.add(dart)
                i, k = dart
                x, n, _, rev, row, e = get(i)
                j, s = n[k], rev[k]
                y, peer, _, back, other, f = get(j)
                assert (peer[s], back[s]) == (i, k)
                guard = row[4 + k] >> 4
                assert guard == other[4 + s] >> 4
                x -= r.BASE
                y -= r.BASE
                if row[7] >> k & other[7] >> s & 1:
                    assert guard in (0, 1) and e[k] == -f[s]
                else:
                    assert guard == 3
                    todo.append((j, s))
                    missing.add(r.edge(x, y))
                face.append(x)
                dart = j, (s + 1) % 3
                if dart == origin:
                    break
            assert len(face) == len(set(face)) == 6
            group.append(face)
        groups.append(group)
    assert need <= seen
    return dict(faces=groups, missing=sorted(map(list, missing)))


if __name__ == "__main__":
    print(
        json.dumps(
            archive(json.loads(PARENT.read_bytes()), Path("../large-defect-collider"))
        )
    )
