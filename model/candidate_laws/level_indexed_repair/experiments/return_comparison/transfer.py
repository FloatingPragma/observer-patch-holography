"""Find matched windows on the same rings without using a common date."""

from collections import Counter, defaultdict
from itertools import groupby
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def capture():
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, prepare

    result = []
    for r in load("rings"):
        for mixed in (False, True):
            a = prepare(r["level"], seed=1478)
            if mixed:
                a.stock[::2] = 3*a.active[::2]
                a.stock[1::2] = a.active[1::2]
            b = Settlement(a).advance()
            c = Settlement(a).advance(reverse=True)
            assert b.settled and c.settled and b.fingerprint() == c.fingerprint()
            sites = r["sites"]
            assert r["doors"] == a.near[sites].tolist()
            assert r["slots"] == a.priority[sites].tolist()
            assert r["names"] == [a.address(u) for u in sites]
            result.append(dict(r, seed=1478, mixed=mixed,
                               books=[b.words(u).tobytes().hex() for u in sites]))
    return result


def load(name):
    return json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))


def qualifies(block, sign):
    if any(block.count(i) != 2 for i in range(6)):
        return False
    cut = next(k for k in range(12) if block[k] < 3 <= block[k-1])
    runs = groupby(block[cut:] + block[:cut], lambda x: x < 3)
    sizes = [len(list(g)) for send, g in runs if send]
    expected = [3, 1, 2] if sign == "forward" else [3, 2, 1]
    return len(sizes) == 3 and any(
        sizes[i:] + sizes[:i] == expected for i in range(3)
    )


def windows(row, i):
    raw = bytes(w & 7 for w in bytes.fromhex(row["books"][i]))
    for end in range(24, len(raw)+1):
        block = raw[end-12:end]
        if raw[end-24:end-12] != block or not qualifies(block, row["sign"]):
            continue
        links = {}
        for j in ((i-1) % 6, (i+1) % 6):
            v = row["sites"][j]
            out = row["doors"][i].index(v)
            inc = row["slots"][i].index(v)+3
            # A common directed key orders the smaller-index payer first.
            ops = (out, inc) if i < j else (inc, out)
            links[j] = tuple(raw.count(op, 0, end) for op in ops)
        actual = raw[end:end+12]
        yield end, links, block == actual, actual


def enrol(pool, length, i):
    def extend(path):
        j = (i+len(path)) % 6
        if len(path) == length:
            if length == 2 or path[-1][1][i] == path[0][1][(i-1) % 6]:
                yield path
            return
        prev = (j-1) % 6
        for item in pool[j][path[-1][1][j]]:
            assert item[1][prev] == path[-1][1][j]
            yield from extend(path + [item])

    for entries in list(pool[i].values()):
        for start in entries:
            yield from extend([start])


def score(row, length):
    pool = [defaultdict(list) for _ in range(6)]
    for i, index in enumerate(pool):
        for item in windows(row, i):
            index[item[1][(i-1) % 6]].append(item)
    counts = Counter()
    witness = None
    for start in range(6 if length == 2 else 1):
        for path in enrol(pool, length, start):
            counts["cuts"] += 1
            counts["exact"] += all(item[2] for item in path)
            aligned = True
            for k, item in enumerate(path):
                i = (start+k) % 6
                j = (i+1) % 6 if length == 6 or k == 0 else start
                pair = path[(k+1) % length]
                for src, dst, u, v in ((item, pair, i, j), (pair, item, j, i)):
                    out = row["doors"][u].index(row["sites"][v])
                    inc = 3 + row["slots"][v].index(row["sites"][u])
                    if src[3].count(out) != dst[3].count(inc):
                        aligned = False
                if length == 2:
                    break
            counts["matched"] += aligned
            if witness is None and all(item[2] for item in path):
                witness = (start, [x[0] for x in path])
    return tuple(counts[k] for k in ("cuts", "exact", "matched")), witness


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--write"]:
        data = gzip.compress(json.dumps(capture()).encode(), mtime=0)
        (HERE / "fresh.json.gz").write_bytes(data)
    fresh = load("fresh")
    if sys.argv[1:] == ["--native"]:
        assert capture() == fresh
    for r in load("rings") + fresh:
        print(r["level"], r.get("seed", 1477), r.get("mixed", True),
              score(r, 6), score(r, 2))
