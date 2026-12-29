"""Acquire the remaining delayed releases. Keep complete books for every meeting."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "relay.py"))
cross = design["cross"]
ARCHIVE = HERE / "windows.json.gz"


def windows(edges, start, d):
    """Follow a lone task. End before the payment to D or to an empty site."""
    turns = edges.copy()
    u = start
    while turns[u] in edges and turns[u] != d:
        v = turns[u]
        yield u, v
        doors = design["contacts"](u)
        turns[u] = doors[(doors.index(v) + 1) % 3]
        u = v


def collect(width):
    echo = runpy.run_path(str(HERE / "echo.py"))
    engine = echo["engine"]
    roster_set = [{}, {}]
    data = {}
    for key, names, old, paths in cross["mounts"]():
        b, u, d, p, q = (names[i] for i in (32674360, 32674367, 32676953, 32676930, 32676940))
        edges = design["stations"](old, paths)
        targets = sorted(set(edges) - {d})
        raw, layouts = cross["screens"](echo["law"], edges, width)
        pair = design["readers"](names, paths)[0]
        for priority, roster in enumerate(roster_set):
            cold, ids = engine["opening"](layouts[priority], raw, names, edges, {b}, pair=pair)
            groups = data[f"{key}/{priority}"] = []
            for prep in (u, b):
                base = echo["grant"](cold, ids, [prep]).advance()
                assert base.settled and base.progress[0] % 2 == 0
                ready = edges | {u: names[32674362]} if prep == u else edges
                accepted, total = [], 0
                for x in targets:
                    first = echo["grant"](base, ids, [x])
                    # An idle first service only occurs for an odd first payer.
                    if x % 2:
                        first.advance(limit=1)
                        assert first.words(ids[x]).size == base.words(ids[x]).size
                    for gap, (src, dst) in enumerate(windows(ready, x, d), 1):
                        before = first.words(ids[src]).size
                        first.advance(limit=1)
                        words = first.words(ids[src])
                        assert words.size == before + 1
                        assert words[-1] == design["contacts"](src).index(dst)
                        if gap == 1:
                            continue
                        for y in targets:
                            run = echo["grant"](first, ids, [y]).advance()
                            assert run.settled
                            total += 1
                            words = run.words(ids[d])[:2]
                            if len(words) < 2 or min(words) < 3:
                                continue
                            if {run.priority[ids[d], w - 3] for w in words} != {ids[p], ids[q]}:
                                continue
                            record = engine["reports"](run, ids, roster)
                            accepted.append([x, gap, y, record])
                groups.append([total, accepted])
    return dict(rosters=roster_set, data=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = collect(4)
    assert data == collect(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print([(n, len(rows)) for group in data["data"].values() for n, rows in group])
