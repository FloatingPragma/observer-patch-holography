"""Optional mounted check of the first three listener comparisons on expanding face sets."""

import argparse
from fractions import Fraction as F
from functools import cache
import json
from pathlib import Path
from struct import Struct

from ...row_02.catalogue_balance.listeners import (
    ARCHIVE,
    INDEX,
    MANIFEST,
    RELEASE,
    RUN,
    checked,
    require,
)

HERE = Path(__file__).resolve().parent
INDEX_FILE = (
    HERE.parents[6]
    / "large-defect-collider/docs/LSS/data/observer-directory/index.json"
)
TAP = (48693644, 0)
AH, AB = (48693617, 2), (48693617, 1)


def geometry(root):
    run = root / RUN
    checked((run / "manifest.json").read_bytes(), MANIFEST)
    index = json.loads(checked(INDEX_FILE.read_bytes(), INDEX))
    require(
        (index["run"], index["release"], index["manifest_sha256"])
        == (RUN, RELEASE, MANIFEST),
        "Wrong acquisition",
    )

    @cache
    def block(b):
        require(b in (1485, 1486), "Outside two checked blocks")
        arrays = []
        for name, fmt in (
            ("core-mask.u8", "B"),
            ("keys.u64", "<Q"),
            ("neighbors.u32", "<3I"),
            ("reverse.u8", "3B"),
            ("rows.u8", "48B"),
        ):
            record = Struct(fmt)
            size = record.size * index["block"]
            with (run / "material" / name).open("rb") as stream:
                stream.seek(b * size)
                arrays.append(
                    (record, checked(stream.read(size), index["blocks"][name][b]))
                )
        return arrays

    @cache
    def dart(d):
        i, s = d
        b, j = divmod(i, index["block"])
        (core,), (key,), adj, rev, row = [
            r.unpack_from(buf, j * r.size) for r, buf in block(b)
        ]
        require(core and row[47], "Uncertified owner")
        return key, (adj[s], rev[s]), (row[7] >> s) & 1

    def mate(d):
        return dart(d)[1]

    def live(d):
        require(mate(mate(d)) == d, "Unpaired seam")
        return dart(d)[2] and dart(mate(d))[2]

    for d, pair in (
        (TAP, (1553752691, 1553752689)),
        (AH, (1553752664, 1553752688)),
        (AB, (1553752664, 1553752667)),
    ):
        require(live(d) and (dart(d)[0], dart(mate(d))[0]) == pair, "Wrong contact")
    return mate, live


def compare(mate, live):
    side = {}

    def face(d):
        # Close under the corner successor and crossing each absent seam.
        if d not in side:
            pending, seen = {d}, set()
            while pending:
                e = pending.pop()
                seen.add(e)
                j, s = mate(e)
                pending.update({(j, (s + 1) % 3)} - seen)
                if not live(e):
                    pending.update({(j, s)} - seen)
            require(side.keys().isdisjoint(seen), "Overlapping faces")
            side.update(dict.fromkeys(seen, frozenset(seen)))
        return side[d]

    def impulse(source):
        # Opposite darts have opposite readings. Keep both ends of every rim edge.
        prev = cur = {source: F(1), mate(source): F(-1)}
        for _ in range(4):
            turn = {f: F(2, 3 * len(f)) * sum(cur.get(d, 0) for d in f) for f in faces}
            prev, cur = (
                cur,
                {
                    d: 2 * cur.get(d, 0)
                    - prev.get(d, 0)
                    - turn.get(side.get(d), 0)
                    + turn.get(side.get(mate(d)), 0)
                    for d in darts
                },
            )
            yield cur[TAP]

    faces = {face(TAP), face(mate(TAP))}
    for count, edges in ((2, 15), (9, 68), (30, 160)):
        if count > 2:
            faces.update({face(mate(d)) for f in faces for d in f if live(d)})
            require({AH, AB, mate(AH), mate(AB)} <= side.keys(), "Missing source face")
        darts = {d for f in faces for d in f if live(d)}
        darts |= {mate(d) for d in darts}
        require((len(faces), len(darts)) == (count, 2 * edges), "Changed rim")
        yield tuple(impulse(AH)), tuple(impulse(AB))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    small, guard, wider = compare(*geometry(parser.parse_args().archive))
    for n, runs in zip((2, 9, 30), (small, guard, wider)):
        for name, readings in zip(("AH", "AB"), runs):
            print(n, name, *readings)
    require(small[0][1] != guard[0][1], "Missing short-rim control")
    for a, b in zip(guard, wider):
        require(a[:3] == b[:3] and a[3] != b[3], "Wrong agreement horizon")
    basis = json.loads((HERE / "record.json").read_bytes())["basis"]
    h, j = wider
    require(
        [list(map(F, row["timed"])) for row in basis]
        == [list(h[:3]), [0, *j[:2]], [0, 0, j[0]]],
        "Timed calibration mismatch",
    )
