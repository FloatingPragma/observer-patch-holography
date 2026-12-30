"""Replay the released blank and retain the two disjoint timing panels."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
F, P, R = 62737, 63112, 62742


def groups(neighbours, depth=6):
    arms = {u: {u} for u in neighbours[F]}
    used = {F, *arms}
    for _ in range(depth):
        reached = defaultdict(set)
        for root, group in arms.items():
            for u in group:
                for v in neighbours[u]:
                    if v not in used and v in neighbours:
                        reached[v].add(root)
        for v, owners in reached.items():
            if len(owners) == 1:
                arms[next(iter(owners))].add(v)
        used.update(reached)
    return arms


def collect(bank, ix, roster, reverse, wait):
    from continuation import reserve, advance_reserved

    end = reserve(bank, {})
    advance_reserved(end, {}, reverse=bool(reverse))
    assert end.settled
    names = {i: u for u, i in ix.items() if end.a.active[i]}
    near = {u: [names.get(v) for v in end.near[i]] for i, u in names.items()}

    def book(u):
        i = ix[u]
        word = end.words(i).tobytes()
        assert word and max(word) < 6
        return near[u], [names.get(v) for v in end.priority[i]], word.hex()

    wide, small = groups(near), groups(near, 5)
    assert all(bank.a.stock[ix[u]] >= 1 for u in wide[P] | wide[R] | {F})
    return dict(books={u: book(u) for u in wide[P] | wide[R] | {F}},
                arms=[sorted(wide[u]) for u in (P, R)],
                small=[sorted(small[u]) for u in (P, R)])


def check(create, flight=False):
    records = {}
    if flight:
        runs = [(n, v) for n in (52, 48, 56, 60) for v in (0, 1)]
        paths = LAB["THREE"]["paths"](2)
        names = LAB["RIG"]["layout"](202, paths)[0]
        prepared = {names[x] for path in paths for x in path}
    else:
        runs = [(64, 1)] + [(n, v) for n in (46, 54, 62, 66) for v in (0, 1)]
    for radius, rev in runs:
        design = ("three", 2 if flight else 6, 1, radius, rev, "last", "three" if flight else "blank")
        trial = LAB["native_trial"](design, "plain", survey=collect, blind=True)
        if flight:
            assert prepared.isdisjoint(trial["cuts"]["books"])
        records[f"{radius}/{rev}"] = trial["cuts"]
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("flights.json.gz" if flight else "panels.json.gz")
    if create:
        with file.open("xb") as dst:
            dst.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(records), "settled panels reproduced")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in ([], ["--record"], ["--flight"], ["--flight", "--record"]):
        raise SystemExit("Enable assertions. Use [--flight] [--record] to create a missing archive.")
    check("--record" in args, "--flight" in args)
