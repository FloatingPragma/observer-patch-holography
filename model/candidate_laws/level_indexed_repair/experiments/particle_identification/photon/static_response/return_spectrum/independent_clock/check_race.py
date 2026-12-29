"""Assign every ticket to the independent loop or the enrolled ring release."""

from collections import defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = HERE.parents[1]


def main():
    master = run_path(str(S / "read.py"))
    for lv, archive in ((1, "small.json.gz"), (202, "books.json.gz")):
        r = json.load(gzip.open(HERE / f"race{lv}.json.gz"))
        ref = master["read_archive"](archive)[0]["far/0"][15]
        names = json.load(gzip.open(S / archive))["sites"]
        target = [names[i] for i in ref]
        for k, row in r.items():
            length, live = map(int, k.split("/"))
            route = row["route"]
            start = route[0]
            assert (
                len(route) == length + 1
                and route[-1] == start
                and set(target) & set(route) == {start}
            )
            observed = defaultdict(list)
            science = defaultdict(deque)
            clock_edges = set()
            for u, v in zip(route, route[1:]):
                observed[u].append(("out", v))
                observed[v].append(("in", u))
                clock_edges.add(tuple(sorted((u, v))))
            measured = defaultdict(list)
            source = []
            for name, raw in row["pages"].items():
                u = int(name)
                near, priority = row["chart"][name]
                for w in bytes.fromhex(raw):
                    v = near[w] if w < 3 else priority[w - 3]
                    e = ("out" if w < 3 else "in", v)
                    clock = tuple(sorted((u, v))) in clock_edges
                    if u == start:
                        source.append((e[0], clock))
                    if clock:
                        measured[u].append(e)
                    else:
                        science[u].append(e)
            assert measured == observed
            progress = 0
            if live:
                assert source[:2] == [("out", True), ("out", False)]
                for a, b in zip(target, target[1:]):
                    if not science[a]:
                        break
                    assert science[a].popleft() == ("out", b) and science[
                        b
                    ].popleft() == ("in", a)
                    progress += 1
                assert bool(row["scienceCatch"]) == (progress == len(target) - 1)
                if length == 8:
                    assert ("in", False) not in source
                else:
                    assert source.index(("in", False)) < source.index(("in", True))
                    assert progress >= 8
                if length == 20:
                    assert progress == len(target) - 1
            assert all(not entries for entries in science.values())
        assert len(r) == 8
    print(
        "No-removal race: 8-link marker arrives before the science return; 12,16,20 after it. On 20 the complete science path reaches its own catch first."
    )


if __name__ == "__main__":
    assert __debug__
    main()
