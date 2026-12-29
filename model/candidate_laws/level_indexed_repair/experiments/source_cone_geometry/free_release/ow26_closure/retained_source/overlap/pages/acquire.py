"""Fixed grants and ordinary pair-page propagation for the two sources."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OVERLAP = HERE.parent
RIG = run_path(str(OVERLAP / "acquire.py"))["RIG"]


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def fixed_path(mesh, interior, start, end):
    names = {2 * h + lane for h in mesh.names for lane in (0, 1)}
    parent = {start: None}
    queue = [start]
    for h in queue:
        if h == end:
            break
        for v in sorted(RIG["chart"](h)):
            if (
                v in names
                and v not in interior
                and v not in parent
                and RIG["working"](202, v // 2)
            ):
                parent[v] = h
                queue.append(v)
    path = []
    while end is not None:
        path.append(end)
        end = parent[end]
    return path[::-1]


def capture(width, modes=("both", "blind"), on_launch=None):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    ref = read(OVERLAP / "books.json.gz")["2"]
    aperture = read(OVERLAP / "aperture/books.json.gz")["2"]
    hubs, groups = ref["hubs"], ref["groups"]
    interior = set(aperture["interior"])
    writers = [side[0] for side in groups]
    callers = [h + 5 for h in writers]
    original, loc, _ = RIG["opening"](0, 1, width)
    path = fixed_path(original, interior, *callers)
    assert len(path) == 23
    middle = len(path) // 2
    receiver = path[middle]
    roster = {}
    lookup = [2 * h + lane for h in original.names for lane in (0, 1)]

    def words(b, start):
        before = start.debit + start.credit
        result = {}
        for i in np.flatnonzero(b.credit + b.debit != before):
            u = lookup[i]

            def address(k):
                return None if k < 0 or k == original.sink else lookup[k]

            roster[str(u)] = {
                "doors": [address(j) for j in original.near[i]],
                "incoming": [address(j) for j in original.priority[i]],
            }
            result[str(u)] = b.words(i)[int(before[i]) :].tobytes().hex()
        return result

    def give(b, grants):
        sites = [loc(h) for h in grants]
        c = reserve(b, sites)
        advance_reserved(c, sites)
        assert c.settled
        return c

    def pages(b, h):
        result = []
        for j in (0, 7):
            encoded = int(b.page[loc(h), j])
            if encoded:
                credit, site = divmod(encoded, 1 << 32)
                result.append([lookup[site - 1], credit])
            else:
                result.append(None)
        return result

    settings = {}
    for mode in modes:
        marks = {h: 16 for h in path}
        marks[callers[0]] = 3
        marks[callers[1]] = 0 if mode == "blind" else 12
        if mode == "guard":
            for h in (groups[0][2], groups[1][1]):
                marks[h] = 16
        mask = original.mask.copy()
        assert not mask.any()
        for h, label in marks.items():
            mask[loc(h)] = label
        mesh = replace(original, mask=mask)
        primed = give(Settlement(mesh).advance(), hubs)
        assert primed.debit.sum() == primed.credit.sum() == 0
        arms = {}
        for arm in ("00", "10", "01", "11"):
            grants = [
                h
                for bit, hub, side in zip(arm, hubs, groups)
                for h in ([hub] * 3 if bit == "1" else side)
            ]
            paid = give(primed, grants)
            jobs = give(paid, hubs)
            assert words(paid, primed) == ref["cases"][arm]["pre"]
            assert words(jobs, paid) == ref["cases"][arm]["probe"]
            assert not jobs.page.any()
            paired = give(jobs, [h for h in callers for _ in range(4)])
            local = {
                str(h): [int(paired.credit[loc(h)]), pages(paired, h)]
                for h in writers + callers
            }
            bank = paired
            stages = []
            for i in range(middle):
                sites = (path[i], path[-1 - i])
                old = bank
                bank = give(bank, [h for h in sites for _ in range(4)])
                if on_launch is not None and i == 8:
                    on_launch(arm, bank, receiver, interior, loc, give, words, pages)
                stages.append(
                    {
                        "words": words(bank, old),
                        "receiver": [
                            int(bank.credit[loc(receiver)]),
                            pages(bank, receiver),
                        ],
                    }
                )
            arms[arm] = {"local": local, "call": words(paired, jobs), "stages": stages}
        settings[mode] = {"marks": marks, "arms": arms}
    return {
        "hubs": hubs,
        "writers": writers,
        "callers": callers,
        "path": path,
        "roster": roster,
        "settings": settings,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    panels = {w: capture(w) for w in (3, 5)}
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print(
        "Both collars reproduced all eight source and blind report preparations per collar."
    )
