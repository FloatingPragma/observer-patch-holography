"""Audit purchases, independent reports and all withheld return measurements."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "audit.py"))
I = run_path(str(HERE / "inverse.py"))
R = run_path(str(HERE / "radar.py"))
P = run_path(str(HERE / "readers.py"))
G = run_path(str(HERE / "ring.py"))
D = run_path(str(HERE / "dials.py"))
H = run_path(str(HERE / "reach.py"))
SHA = {
    "ring": "23414b771e4f517babde799abcdd8c696c877d5b2cd50dca2fdcdf1d52a3b524",
    "calibration": "e7b83c4b0926c88df50195e044a08b7fa4ed5e3e872fa93025614b857fd27af1",
    "forecast": "88c0aee7ddb79a415b8a4a3272195e19dc40a5de3e70fdf9377b915abb2af2fd",
    "signals": "43e2f2092dffee177e431b06966caef5a7e34513cec6b01360c2047a381198bf",
    "pressure": "9ec4f7eb8ef4c29dd005ff22b3a1c81c2d74f62c725abd4fd01d04a6b4bedde7",
    "pairs": "6e646c0ca8a6fa229e85836c085cb8337bd0c8cc9e1ffe40b1cebcf9f76b9a46",
}
PAIRS = [(6, 21), (6, 13), (6, 29), (32, 21), (32, 3), (32, 11)]
THIN = {
    (63452, False): (3755, 3414, 2840, 3137, 333, 1789),
    (63452, True): (3846, 3571, 2840, 3137, 333, 1789),
    (63453, False): (3802, 3390, 2862, 3152, 322, 1743),
    (63453, True): (3889, 3552, 2862, 3152, 322, 1743),
}


def read(name):
    raw = lzma.decompress((HERE / (name+".json.xz")).read_bytes())
    assert sha256(raw).hexdigest() == SHA[name]
    return json.loads(raw)


def turns(words):
    output = []
    for w in words:
        ports = w.translate(A["CODE"])
        total = ports.count(0)
        assert ports.count(1) == ports.count(2) == total
        output.append(total)
    return output


def paid(d, words, previous, deposits):
    A["match"](d, words, deposits=dict(enumerate(deposits)))
    for prior, current in zip(previous, words, strict=True):
        last = next(b % 8 for b in reversed(prior) if b % 8 < 3)
        first = next(b % 8 for b in current if b % 8 < 3)
        assert (last+1) % 3 == first
    return turns(words)


def credits(words):
    return [sum(codes.count(i) for i in (3, 4, 5))
            for codes in (w.translate(A["CODE"]) for w in words)]


def plus(a, b):
    return [x+y for x, y in zip(a, b, strict=True)]


def calibration(base, frozen, seed, flip):
    d = base["opening"]
    assert d["law"] == "level_indexed_repair/0.1"
    assert d["options"] == dict(level=0, seed=seed, placement=1, stock=4, reverse_priority=flip)
    assert d["names"] == [[str(u//2), u % 2] for u in range(38)]
    opening, purchase = A["tape"](d), A["tape"](base["purchase"])
    grant = [6480*int(u in (21, 32, 22)) for u in range(38)]
    # Only the single full-turn reading at each station enters the inverse.
    result = I["forecast"](turns(purchase), grant)
    assert result == frozen and result["sizes"] == [14, 33, 38]
    assert result["graph"] == [sorted(v for v in row if v != d["sink"]) for row in d["graph"]]
    A["match"](d, opening)
    paid(d, purchase, opening, grant)
    return purchase, plus(credits(opening), credits(purchase))


def funding(plan, p):
    supply = [3+p*(3-len(row)) for row in plan["graph"]]
    turns = [t+p for t in plan["pulses"][2]["turns"]]
    return dict(grants=supply, turns=turns,
                credits=[3*t-n for t, n in zip(turns, supply, strict=True)])


def compare(base, record, plan, cuts, previous, thin, p=None):
    d = base["opening"]
    key = d["options"]["seed"], d["options"]["reverse_priority"]
    assert key == (record["seed"], record["flip"])
    assert record.get("pressure") == p
    if key[0] == 63455:
        pairs = list(G["PAIRS"])
    elif key[0] == 63454:
        pairs = list(product(P["X"], P["Y"]))
    else:
        pairs = PAIRS if p is None else PAIRS+[(10, 33)]
    named = record["readers"]
    assert [tuple(x["pair"]) for x in named] == pairs
    assert all(len(x["reports"]) == len(record["pulses"]) for x in named)
    wanted = plan["pulses"] if p is None else [funding(plan, p)]
    degree = list(map(len, plan["graph"]))
    total = 0
    for i, (trial, prediction) in enumerate(zip(record["pulses"], wanted, strict=True)):
        words = A["tape"](trial)
        assert paid(d, words, previous, prediction["grants"]) == prediction["turns"]
        assert credits(words) == prediction["credits"]
        for u, word in enumerate(words):
            points = D["audit"](word)
            if p is not None:
                begins = word[0] % 8 < 3
                assert len(points) >= 9
                for k, (count, _) in enumerate(points[:9], 1):
                    visits = k-1+int(begins)
                    lost = max(0, visits-p-1) if begins and degree[u] == 2 else 0
                    assert count == 3*visits-lost
                if u == 33 and p == 6 and key in THIN:
                    assert points[5:8] == [(18, 12), (21, 14), (23, 16)]
        if key[0] == 63455:
            native = G["read"](words, named)
        elif key[0] == 63454:
            native = P["matrix"](words, named)
        else:
            native = P["pairs"](words, named, i, degree)
        issues, reports = R["columns"](d, words)
        total += sum(R["compare_marks"](x["pair"], x["reports"][i], cuts, reports) for x in named)
        groups = [P["local"](w)[1] for w in words]
        rows = list(R["measure"](words, plan, issues, reports))
        assert len(rows) == 4218
        losses = Counter()
        changes = 0
        for tag, reading, checks in rows:
            u, v, j = tag
            arrival, reply, gap = reading
            assert arrival and reply
            dist = plan["distance"][u][v]
            elapsed = groups[u][reply]-groups[u][j*degree[u]]
            if tag in native:
                assert native[tag] == (*reading, elapsed)
            if p is not None:
                loss = max(0, j+dist-p-1) if degree[u] == 2 and words[u][0] % 8 < 3 else 0
                assert gap == 3*dist-loss and elapsed == dist
                losses[loss] += 1
            elif i < 2:
                assert all(checks) and elapsed == dist
                if key == (63452, False) and tag == (3, 25, 3) and i == 1:
                    assert reading == (13, 19, 12)
            else:
                if tag in thin[0]:
                    assert gap == 3*dist
                if tag in thin[1]:
                    assert checks[2]
                if not checks[-1] and degree[u] == degree[v] == 3:
                    changes += 1
                if key == (63452, False) and tag == (3, 25, 3):
                    assert dist == 4 and reading == (13, 22, 15)
        assert len(native) == len(pairs)*6
        if p is not None:
            assert losses == ({0: 4209, 1: 9} if p == 7 else {0: 4173, 1: 36, 2: 9})
            if key in THIN:
                assert native[33, 10, 3] == (16, 15, 8+p, 5)
            print(*key, p, "losses", dict(losses))
        elif i < 2:
            assert min(map(R["streak"], words)) >= 9
        else:
            hits = tuple(map(sum, zip(*(c for _, _, c in rows), strict=True)))
            misses = sum(not all(c[-2:]) for _, _, c in rows)
            assert (*hits, changes, misses) == THIN[key]
            print(*key, "thin", hits, changes)
        previous = words
        cuts = plus(cuts, prediction["credits"])
    return total


def check():
    plan = read("forecast")
    assert [sum(t["turns"]) for t in plan["pulses"]] == [4384, 1400, 1096]
    assert Counter(d for row in plan["distance"] for d in row if d) == {
        1: 108, 2: 204, 3: 384, 4: 432, 5: 230, 6: 48}
    assert [4*t for t in plan["pulses"][2]["turns"]] == plan["pulses"][0]["turns"]
    assert funding(plan, 8) == plan["pulses"][1]
    thin = H["certify"](plan)
    P["controls"]()
    total = 0
    for (seed, flip), base, run, branches in zip(
            THIN, read("calibration"), read("signals"), read("pressure"), strict=True):
        words, cuts = calibration(base, plan, seed, flip)
        total += compare(base, run, plan, cuts, words, thin)
        for p, branch in zip((7, 6), branches, strict=True):
            total += compare(base, branch, plan, cuts, words, thin, p)
    for flip, case in zip((False, True), read("pairs"), strict=True):
        base = case["base"]
        words, cuts = calibration(base, plan, 63454, flip)
        total += compare(base, case["run"], plan, cuts, words, thin, 6)
    assert total == 42128
    print("first three seeds", total)
    for flip, case in zip((False, True), read("ring"), strict=True):
        base = case["base"]
        words, cuts = calibration(base, plan, 63455, flip)
        total += compare(base, case["run"], plan, cuts, words, thin, 6)
    print("sharp symmetric error", G["controls"]())
    assert total == 52748
    print("native foreign credits", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
