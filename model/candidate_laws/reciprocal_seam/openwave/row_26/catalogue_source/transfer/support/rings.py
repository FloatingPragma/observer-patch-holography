"""Extend the authenticated OW-02 escape aperture by two propagation rings."""

from functools import cache
import json
from struct import Struct

from .....row_02.catalogue_balance.listeners import (
    RUN,
    RELEASE,
    ARCHIVE,
    MANIFEST,
    INDEX,
    checked,
    require,
    A,
)
from .....row_02.enclosure.transport.transfer.escape.measure import BASE, TAPS, edge


def native(root, base):
    run = json.loads(checked((root / RUN / "manifest.json").read_bytes(), MANIFEST))
    index = json.loads(
        checked((base / "data/observer-directory/index.json").read_bytes(), INDEX)
    )
    require(
        (index["run"], index["release"], index["manifest_sha256"])
        == (run["run"], run["release"], MANIFEST)
        == (RUN, RELEASE, MANIFEST),
        "Acquisition",
    )
    arrays = {}
    for name, fmt in {
        "core-mask.u8": "B",
        "keys.u64": "<Q",
        "neighbors.u32": "<3I",
        "ports.u8": "3B",
        "reverse.u8": "3B",
        "rows.u8": "48B",
        "electric.i8": "8b",
    }.items():
        record = Struct(fmt)
        require(index["widths"][name] == record.size, "Record width")
        size = record.size * index["block"]
        for block in (1485, 1486):
            with (root / RUN / "material" / name).open("rb") as f:
                f.seek(block * size)
                buf = checked(f.read(size), index["blocks"][name][block])
            arrays[block, name] = record, buf

    @cache
    def get(i):
        group, j = divmod(i, index["block"])
        require(group in (1485, 1486), "Outside the authenticated block")
        values = [
            fmt.unpack_from(buf, j * fmt.size)
            for (b, _), (fmt, buf) in arrays.items()
            if b == group
        ]
        core, (key,), peers, ports, reverse, row, electric = values
        require(core == (1,) and row[47] == 1, "Uncertified owner")
        return key, peers, ports, reverse, row, electric

    return get


def archive(collider):
    # Join native faces across every abstention.
    get = native(ARCHIVE, collider.resolve() / "docs/LSS")
    missing, index = set(), {}

    def face(start):
        pending, seen, rims, across = [start], set(), [], {}
        while pending:
            d = first = pending.pop()
            if first in seen:
                continue
            ring = []
            while True:
                assert d not in seen
                seen.add(d)
                i, s = d
                x, peers, _, reverse, row, e = get(i)
                j, t = peers[s], reverse[s]
                y, others, _, back, peer, f = get(j)
                assert (others[t], back[t]) == (i, s)
                x, y = x - BASE, y - BASE
                assert index.setdefault(x, i) == i
                guard = row[4 + s] >> 4
                assert guard == peer[4 + t] >> 4
                if (row[7] >> s) & (peer[7] >> t) & 1:
                    assert guard in (0, 1) and e[s] == -f[t]
                    across[x, y] = (j, t)
                else:
                    assert guard == 3
                    missing.add(edge(x, y))
                    pending.append((j, t))
                ring.append(x)
                d = j, (t + 1) % 3
                if d == first:
                    break
            assert len(ring) == len(set(ring)) == 6
            rims.append(ring)
        return rims, across

    faces, opposite = [], {}

    def include(d):
        rims, peers = face(d)
        assert opposite.keys().isdisjoint(peers)
        faces.append(rims)
        opposite.update(peers)

    for k in range(3):
        include((A, k))
    for x, y in list(opposite):
        if (y, x) not in opposite:
            include(opposite[x, y])
    for x, y in TAPS:
        if (y, x) not in opposite:
            include(opposite[x, y])
    for v in set(sum([r[0] for r in faces[:3]], [])):
        _, _, _, _, row, _ = get(index[v])
        assert sum(x == v for x, _ in opposite) == sum(
            r >> 4 in (0, 1) for r in row[4:7]
        )
    ends = [len(faces)]
    for _ in range(2):
        for x, y in list(opposite):
            if (y, x) not in opposite:
                include(opposite[x, y])
        ends.append(len(faces))
    return dict(ends=ends, faces=faces, missing=sorted(map(list, missing)))
