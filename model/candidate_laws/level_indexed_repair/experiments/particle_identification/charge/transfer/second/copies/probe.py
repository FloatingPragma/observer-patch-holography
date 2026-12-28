"""Commission the five location probes without any of the signed releases."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from acquire import physical, measure  # noqa: E402


def discover(s, u):
    names = [s]
    parent = {}
    for j in names:
        doors = physical.chart(j)
        k = doors.index(parent.get(j, u))
        for v in doors[k:] + doors[:k]:
            if v not in parent and v != s:
                names.append(v)
                parent[v] = j
        if len(names) > 413:
            break
    return [(parent[names[n]], names[n]) for n in (44, 237, 240, 261, 413)]


def replay(width):
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    settings = [discover(*group[:2]) for group in old["guides"]]
    cover = {j for group in settings for j, v in group}
    for _ in range(width):
        cover |= {j for v in cover for j in physical.chart(v)}
    base = physical.native_map(cover)
    ids = {
        2 * h + lane: 2 * i + lane
        for i, h in enumerate(base.names)
        for lane in range(2)
    }
    books = {}
    rosters = [{}, {}]
    for priority, roster in enumerate(rosters):
        order = base.priority if priority else np.sort(base.near, axis=1)
        if not priority:
            order[order == base.sink] = -1
        for i, group in enumerate(settings):
            for k, (j, target) in enumerate(group):
                hand = np.zeros_like(base.hand)
                hand[ids[j]] = physical.chart(j).index(target)
                for v in physical.chart(j):
                    if not physical.drain(v // 2):
                        hand[ids[v]] = physical.chart(v).index(j)
                mesh = replace(
                    base, hand=hand, stock=np.zeros_like(base.stock), priority=order
                )
                cold = physical.Settlement(mesh).advance()
                for n in (0, 6):
                    _, row = measure(cold, ids, [j] * n, roster)
                    books[f"{i}/{k}/{priority}/{n}"] = row
    return dict(books=books, rosters=rosters, settings=settings)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Optional --record creates a missing archive.")
    result = replay(3)
    assert result == replay(5)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Five location probes plus blanks on six empty apparatuses, two orders and two collars."
    )
