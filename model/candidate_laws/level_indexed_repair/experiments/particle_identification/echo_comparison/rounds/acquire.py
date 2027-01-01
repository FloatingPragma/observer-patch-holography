"""Export local closes and reported credits from matched payments on complete spheres."""
from bisect import bisect_left
from functools import lru_cache
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "check.py"))
R = P["R"]
HOMES = (0, *R["PARTNERS"])


def opening(seed, flip):
    bank = R["acquire"](seed, flip)
    digest = sha256(bank.tape).hexdigest()
    if seed == 1477:
        if flip:
            expected = json.loads((P["DISPATCH"] / "reorder.json").read_text())["reversed_tape"]
        else:
            expected = json.loads((P["DISPATCH"] / "results.json").read_text())[0]["tape_sha256"]
        assert digest == expected
    print(seed, flip, digest, flush=True)
    books = {int(u): R["journal"](bank.a, u, bank.words(u)) for u in np.flatnonzero(bank.a.active)}
    return bank, R["Paths"](books, bank.a), digest


def closes(bank, paths):
    cuts = {}
    for u in HOMES:
        paid = np.flatnonzero((bank.words(u) & 7) >= 3)
        ends = np.flatnonzero(np.diff(paid, append=len(bank.words(u))+1) > 1)+1
        assert 1 <= np.diff(np.r_[0, ends]).min() and np.diff(np.r_[0, ends]).max() <= 3
        cuts[u] = ends
    table = {}
    for u in HOMES:
        marks = paths.marks(u)
        for v in HOMES:
            if u == v:
                continue
            column = np.asarray(paths.row(marks, v))
            if (u, v) in ((0, 7), (7, 0)):
                assert np.array_equal(column, bank.front[int(v == 7), :len(column)])
            table[f"{u}/{v}"] = column[cuts[v]-1].tolist()
    return dict(cuts={str(k): v.tolist() for k, v in cuts.items()}, marks=table)


def legs(bank, paths, requests):
    """All first suppliers can win a priority tie. Keep outer bounds jointly."""
    @lru_cache(None)
    def positions(v):
        return np.flatnonzero((bank.words(v) & 7) >= 3)

    result = []
    for source in HOMES:
        wanted = sorted(item for item in requests if item[0] == source)
        if not wanted:
            continue
        marks = paths.marks(source)

        @lru_cache(None)
        def span(v, k):
            if v == source:
                return 0, 0, ()
            i = paths.start[v]
            j = bisect_left(marks, k, i+1, paths.start[v+1])-i
            assert marks[i+j] == k
            pos = positions(v)
            exits = []
            for r in range(j, len(pos)+1):
                if pos[r-1]-pos[j-1] != r-j:
                    break
                if marks[paths.paid[i+r]] == k:
                    u = paths.priority[v][paths.slots[v][r-1]]
                    a, b, _ = span(u, k)
                    exits.append((a+1, b+1, u))
            return min(x[0] for x in exits), max(x[1] for x in exits), sorted(x[2] for x in exits)

        for u, v, k, j in wanted:
            delivered = paths.row(marks, v)
            first = bisect_left(delivered, k)+1
            assert delivered[first-1] == k == delivered[j-1]
            pos = positions(v)
            assert pos[j-1]-pos[first-1] == j-first
            lo, hi, payers = span(v, k)
            steps = paths.trace(marks, u, k, v, first)
            assert lo <= len(steps) <= hi and steps[-1][0] in payers and steps[0][:3] == (u, k, k)
            result.append([u, v, k, j, lo, hi, payers, steps])
        span.cache_clear()
    return result


def settle(seed):
    bank, paths, digest = opening(seed, False)
    table = closes(bank, paths)
    print("Closed marks", seed, flush=True)
    test = run_path(str(HERE / "read.py"))
    census, hits = test["scan"](table)
    requested = {leg for hit in hits for leg in hit[4]}
    print("Tests", census, "distinct legs", len(requested), flush=True)
    traces = legs(bank, paths, requested)
    return dict(tape=digest, readings=table, traces=traces)


def reverse(seed, panel):
    bank, paths, digest = opening(seed, True)
    assert closes(bank, paths) == panel["readings"]
    panel["reverse"] = digest


def run(seed, save):
    panel = settle(seed)
    reverse(seed, panel)
    raw = json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"{seed}.json.gz"
    if save:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(seed, sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new evidence.")
    for seed in (20270131, 1477):
        run(seed, bool(sys.argv[1:]))
