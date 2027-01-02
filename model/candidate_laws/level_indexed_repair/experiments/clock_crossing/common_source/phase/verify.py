"""Verify the frozen displacement and receipt predictions on both complete spheres."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
Reader = run_path(str(HERE / "reader.py"))["Reader"]
B = run_path(str(HERE / "books.py"))
TAPS = ((2, 5, 14), (0, 1, 2))
SCALE = (6480, 370493323200)
SHA = ("b8ea849660dda30a67da21d47ab62fe687c786491eb14d8d585477bc69361141",
       "049125d36ee8f26bcf21c58b024c97a67b68550fa8f43aa5c3c7dcdc7383e0e6")


EXTRA = ("a320b4765cc67d04f9cc147d0dddf4998e922a3a4b9c267924bc84558957f869",
         "c293e3e824f586330fe6721e7155f79edc08129c7b19e03094571c1186b3bb26")


def load(level, withheld=False):
    prefix = "withheld" if withheld else "level"
    raw = lzma.decompress((HERE / f"{prefix}{level}.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == (EXTRA if withheld else SHA)[level]
    return json.loads(raw)


def tape(trial):
    return [bytes.fromhex(w) for w in trial["tape"]]


def prepare(d, level, flip, withheld=False):
    n = (38, 158)[level]
    assert d["law"] == "level_indexed_repair/0.1"
    assert d["options"] == dict(level=level, seed=63457+level+2*withheld, placement=1, stock=4,
                                reverse_priority=flip)
    assert d["names"] == [[str(u//2), u % 2] for u in range(n)]
    words = tape(d)
    assert len(words) == len(d["graph"]) == len(d["intake"]) == n
    assert d["sink"] == n+2
    for u, row in enumerate(d["graph"]):
        assert len(row) == len(set(row)) == 3
        assert set(row) <= set(range(n)) | {n+2}
        assert sorted(v for v in row if v < n) == sorted(v for v in d["intake"][u] if v >= 0)
        assert all(u in d["graph"][v] for v in row if v < n)
        assert set(B["doors"](words[u])) == {0, 1, 2}
    B["matching"](d, words, ())
    first = [B["doors"](w)[-1] for w in words]
    if level == 0:
        prior = run_path(str(HERE.parent / "survey" / "verify.py"))["read"]("forecast")
        assert prior["graph"] == [sorted(v for v in row if v < n) for row in d["graph"]]
    return Reader(d["graph"], first, TAPS[level], SCALE[level])


def row_limit(reader):
    """For every pair of individual inverse rows exhibit at least one collision."""
    n = reader.n
    assert n == 38
    pairs = list(combinations_with_replacement(range(n+1), 2))
    offsets = []
    for row in reader.green:
        padded = row+[0]
        offsets.append([(padded[a]+padded[b]) % reader.scale for a, b in pairs])
    for a, b in combinations(offsets, 2):
        assert len(set(zip(a, b, strict=True))) < len(pairs)


def one(d, words, r, source, counts):
    ends = list(r.initial)
    local = Counter()
    crossed = Counter()
    stamps = [[] for _ in words]
    for length, (u, door, v) in enumerate(B["chain"](d, words, source), 1):
        ends[u] = door
        if v >= r.n:
            continue
        local[v] += 1
        crossed[u, v] += 1
        obs = r.observe(ends)
        pair, transfers = r.single(obs)
        assert transfers == length
        if source == v:
            assert pair is None
            counts["return"] += 1
        else:
            assert pair == ((source,), (v,))
        # Hide the door at v and give only the two endpoint names.
        hidden = ends.copy()
        hidden[v] = None
        assert r.hidden(hidden, source, v) == local[v]
        counts["withheld"] += 1
        # A second positive timing. Charge two instead of one on the first
        # working contact of this trajectory. Compare at each receipt.
        edge = next(iter(crossed))
        counts["repeated"] += int(crossed[edge] > 1)
        src, dst = pair if pair else ((), ())
        extra = r.tickets(obs, src, dst, *edge)
        assert extra == crossed[edge]
        stamps[v].append((length, length+extra))
    for readings in stamps:
        for a, b, c in zip(readings, readings[1:], readings[2:]):
            if (b[0]-a[0])*(c[1]-b[1]) != (c[0]-b[0])*(b[1]-a[1]):
                counts["changed ratios"] += 1


def two(d, words, r, grants, incoming, counts):
    for u, row in enumerate(incoming):
        if not row:
            continue
        for credit in sorted({1, len(row)}):
            end = row[credit-1][0]+1
            cuts = B["past"](incoming, u, end)
            ends, active, pending = B["frontier"](d, words, cuts, grants, r.initial)
            obs = r.observe(ends)
            result = r.destinations(obs, grants)
            assert result == active
            assert pending[u] == 0
            assert r.count(obs, grants, result, u) == credit
            ends[u] = None
            predicted, fits, rejected = r.incoming(ends, grants, u)
            assert Counter(predicted) == Counter(v for _, v, _ in row[:credit])
            counts["negative"] += rejected
            counts["multiple"] += int(fits > 1)
            counts["pair cuts"] += 1
            counts["in flight"] += sum(pending.values())
            counts["double"] += int(active == (u, u))


def score(data, level, flip):
    r = prepare(data, level, flip)
    n = r.n
    assert len(r.pairs) == (780, 12720)[level]
    if not level and not flip:
        row_limit(r)
    wanted = [(u,) for u in range(n)]
    if not level:
        wanted.extend(combinations_with_replacement(range(n), 2))
    else:
        for i in range(0, n, 7):
            wanted.extend([(i, i), (i, (i+17) % n)])
    wanted.extend([(0, 0, 0), tuple(sorted(r.chart[0]))])
    counts = Counter()
    controls = []
    for trial, buyers in zip(data["trials"], wanted, strict=True):
        assert tuple(trial["buyers"]) == buyers
        words = tape(trial)
        spent, received, incoming = B["matching"](data, words, buyers, r.initial)
        ends = [(B["doors"](word) or [a])[-1] for a, word in zip(r.initial, words, strict=True)]
        obs = r.observe(ends)
        if len(buyers) == 3:
            controls.append((ends, spent, received))
            continue
        inferred = r.pairs[obs[0]]
        assert inferred == tuple(sorted(buyers))
        assert r.count(obs, inferred, ()) == sum(spent)
        assert [r.count(obs, inferred, (), i) for i in range(n)] == received
        counts["closed"] += 1
        if len(buyers) == 1:
            one(data, words, r, buyers[0], counts)
        else:
            two(data, words, r, buyers, incoming, counts)
    (a, issued, heard), (b, paid, other) = controls
    assert a == b
    assert issued == [x+3*int(i == 0) for i, x in enumerate(paid)]
    assert heard == [x+int(i in r.chart[0]) for i, x in enumerate(other)]
    return dict(counts)


def check():
    for level in (0, 1):
        for flip, data in zip((False, True), load(level), strict=True):
            counts = score(data, level, flip)
            print(level, flip, counts, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
