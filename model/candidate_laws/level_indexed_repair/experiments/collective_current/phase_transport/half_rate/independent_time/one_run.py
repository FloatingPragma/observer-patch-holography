"""Run one translated shot and a separate, unprobed price assay for each opening."""
import gzip
from hashlib import sha256
from itertools import groupby, islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FULL = run_path(str(HERE / "alias_run.py"))
LAB = FULL["LAB"]
LAYOUT = LAB["DESIGN"]["layout"]


def prefix(word):
    # The reader uses at most 28 groups. Include another to close the last.
    groups = groupby(word, lambda v: v % 8 >= 3)
    return bytes(q for _, group in islice(groups, 29) for q in group).hex()


def main():
    raw = gzip.decompress((HERE / "aliases.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "c724ee63b0a961803a3e500f58366d5acd39cc995ec9a81db31fc0ef05383c1b"
    starts = [(amounts, doors) for amounts, doors, *_ in json.loads(raw)]
    _, _, old, source, _ = LAYOUT(5)
    _, readers, rings, chart, sites = LAYOUT(202)
    units = rings[1][:7]
    s = readers[1][3]
    door = chart[s][0].index(units[0])
    def offset(c, ring, u):
        return next(c[u][0].index(v) for v in ring if v in c[u][0])
    turns = [offset(chart, units, u)-offset(source, old[1], v)
             for u, v in zip(units, old[1][:7], strict=True)]
    table = list(LAB["DESIGN"]["designs"](6))[2]
    data = {}
    for reverse in (False, True):
        parent, nodes, _ = LAB["LAB"]["prepare"](202, reverse, chart, sites, rings, "---", table)
        trials, base = [], {}
        for amounts, doors in starts:
            local = [(k+j) % 3 for k, j in zip(doors, turns, strict=True)]
            b = FULL["launch"](parent, nodes, units, amounts, local)
            shot = LAB["probe"](b, nodes, [], rings[1], readers[1], chart, reverse, 3, 1, 2)
            while sum(int(w) % 8 == door for w in b.words(nodes[s])) < 5:
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            bids = {str(v): LAB["PRICE"]["purchase"](b, nodes[v], False) for v in units}
            b.advance(reverse=reverse)
            assert b.settled
            books = {str(v): prefix(b.words(i).tobytes()) for v, i in nodes.items()}
            if not base:
                base = books
            diff = {v: w for v, w in books.items() if w != base[v]}
            trials.append([amounts, local, diff, shot, bids])
        data[str(int(reverse))] = [base, trials]
        print(reverse, len(trials), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "one.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
