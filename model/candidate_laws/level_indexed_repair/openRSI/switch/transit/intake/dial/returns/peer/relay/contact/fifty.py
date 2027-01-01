"""Can the credit reports at 69 reproduce four intervals of the retained comparison?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "route.py"))
W = V["W"]
H = run_path(str(HERE.parents[1] / "drift/pulses/arrival.py"))
old = H["R"]["D"]["PEER"]["RAW"]["opening"]["A"]
DIGEST = "70ddde49b37eaa03c9fbd554c2ea44bf5ff9495628f06c6ba63e6b25b62ba548"
TEST = ("119", "17", "176", "178")


def credits(w, r):
    ports = {int(u): v for u, v in r["roster"].items()}
    words = {
        u: H["D"]["N"]["S"]["answer"](u, bytes.fromhex(old.get(str(u), "")), ports)
        + w.get(u, ())
        for u in set(w) | set(map(int, old))
    }
    sends = defaultdict(list)
    for u, row in words.items():
        h = 0
        for flag, v in row:
            if flag:
                h += 1
            else:
                sends[u, v].append(h)
    links = defaultdict(list)
    for u, row in words.items():
        count = Counter()
        for flag, v in row:
            if flag:
                links[u].append((v, sends[v, u][count[v, u]]))
                count[v, u] += 1
    marks = [{}]
    for t in range(1, len(links[69]) + 1):
        last = marks[-1].copy()
        todo = [(69, t)]
        while todo:
            u, n = todo.pop()
            i = last.get(u, 0)
            if i < n:
                last[u] = n
                todo.extend(links[u][i:n])
        marks.append(last)
    return marks


def acquire():
    lab = run_path(str(HERE.parents[1] / "acquire.py"))
    n = lab["NATIVE"]
    arm = lab["SOURCE"]["A"]
    source = n["SOURCE"][arm]
    orders = run_path(str(HERE / "extra.py"))["orders"](source["start"])
    orders = {k: plan + ((None, 54, 1),) for k, plan in orders.items()}
    for k in orders:
        if k != "base":
            source["collar"]["grants"].setdefault(k, 0)
    control = V["R"]["T"]["F"]["archive"](HERE, "addition", V["DIGEST"])

    def register(reader, plans):
        out = {}
        for reverse in (False, True):
            batch = n["record"](
                reverse, False, readers=(reader, 69), transfers=plans, arms=(arm,)
            )[arm]
            assert batch.keys() == plans.keys()
            for key, entry in batch.items():
                marks = entry.pop("front")
                assert control[key][0] == entry
                assert out.setdefault(key, marks) == marks
        return out

    assert orders.keys() == control.keys()
    short = {k: orders[k] for k in ("base", *TEST)}
    extra = {str(u): register(u, short) for u in (100, 12, 178, 182)}
    return {"50": register(50, orders), **extra}


def rows(w, r, z):
    for lo, h in ((59, 62), (62, 84), (73, 75), (82, 84)):
        i, j = V["B"]["entries"](w, r, 69, (lo, h))
        gains = Counter(w[69][i:j])
        gains.update({v: z[h].get(v, 0) - z[lo].get(v, 0) for v in z[84] if v % 2 == 0})
        assert min(gains.values()) >= 0
        yield gains


def four(data):
    # Each column is either a directed local count or the gain reported by an even partner.
    multipliers = ((2, 2, -5), (-1, 18, 0), (-2, -8, 0), (0, 10, -3))
    for v in set().union(*(set(row) for k in TEST for row in data[k])):
        total = data["119"][0][v]
        for key, (i, j, k) in zip(TEST, multipliers, strict=True):
            a, b, c, d = [row[v] for row in data[key]]
            total += i * (4 * b - 26 * a) + j * (4 * c - 4 * a) + k * (4 * d - 2 * a)
        assert total <= 0
    for key in ("base", *TEST):
        vals = [20 * t[100] + 87 * t[12] + 10 * t[178] + 17 * t[182] for t in data[key]]
        assert vals == (
            [586, 3741, 495, 339] if key == "178" else [576, 3744, 576, 288]
        )


def check():
    raw = decompress((HERE / "fifty.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    all_marks = json.loads(raw)
    register = all_marks["50"]
    data = {}
    cache = {}
    tally = Counter()
    long = 0
    gap = V["gap"]
    for key, w, r, _ in V["read"]():
        es = V["include"](w, r)
        if es is None:
            continue
        signature = tuple(sorted(es))
        if signature not in cache:
            cache[signature] = V["timing"](es)
        flags, basis, _, _ = cache[signature]

        def zero(g, h, n):
            return not W["reduce"](W["plus"](g, h, -n), basis)

        doubled = zero(gap(73, 75), gap(82, 84), 2)
        start = r["start"]["69"][0]
        assert start == 45
        m = register[key]["69"]

        def mark(j):
            return m[j - start - 1]

        x, y = mark(75) - mark(73), mark(84) - mark(82)
        i, j, h, k = V["B"]["entries"](w, r, 69, (73, 75, 82, 84))
        same = w[69][i:j] == w[69][h:k]
        tally[doubled, same, x, y] += 1
        if flags[1]:
            long += 1
            assert 2 * (mark(84) - mark(62)) != 13 * (mark(62) - mark(59))
        if key not in (*TEST, "base"):
            continue
        assert flags[1] and doubled
        assert zero(gap(73, 75), gap(59, 62), 1)
        assert zero(gap(82, 84), gap(59, 62), F(1, 2))
        z = credits(w, r)
        assert [p.get(50, 0) for p in z[start + 1 :]] == m
        for u in (100, 12, 178, 182):
            assert [p.get(u, 0) for p in z[start + 1 :]] == all_marks[str(u)][key]["69"]
        data[key] = list(rows(w, r, z))
        if key == "base":
            assert tuple(mark(n) for n in (59, 62, 73, 75, 82, 84)) == (
                79,
                83,
                97,
                101,
                110,
                112,
            )
            assert same and w[69][i:j] == ((0, 98), (0, 96), (0, 44), (1, 44), (1, 96))
            a, b = data[key][2:]
            assert {
                u
                for u in a.keys() | b.keys()
                if isinstance(u, int) and a[u] == 2 * b[u] > 0
            } == {50}
    assert len(register) == 161 and long == 113
    assert tally == {
        (True, True, 4, 2): 95,
        (True, False, 4, 2): 25,
        (False, True, 4, 2): 1,
        (False, False, 4, 2): 3,
        (False, False, 5, 2): 2,
    }
    four(data)
    print(
        "69 receives 50's 4:2 on all 120 forced splits. Four purchases exclude a common timer."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Add --acquire for both traversals.")
    if sys.argv[1:]:
        assert (
            sha256(
                json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            == DIGEST
        )
    check()
