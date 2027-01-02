"""Check the frozen periods on the directed tickets, using only integer and rational arithmetic."""

from fractions import Fraction as F
from hashlib import sha256
import json
import lzma
from math import lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "verify.py"))
A, C = READER["A"], READER["C"]
SHA = {
    63430: "b37f1f4b0167b2d9bc698c659290a0949c844c533696ea1d1809104826ecc7e0",
    63431: "72af93956bd9ee76ba01e062baac93bbf9642d64024308b5ef9b4d7c4b8c2be2",
    63432: "a44dc08092c9663d8a9927f55dc32644b26ae79005d7974f8c4f552c94afe9df",
    63433: "237d4adbf9532a3642700419a21162bea51a54cc8803cb8cf7fadbe0493f91c6",
    63434: "b21b83999f55700878821603fc90f786b8752e1140da472ab4483f25e29b6108",
    63435: "f5fabab4c1bf23e69982fc26517f7bc576cbd2c126511a6961e071b894cdc6d4",
    63436: "2d05ec066e6135ed79d128d0c3a2912e6754f39b71256a894a28f50f086b15b4",
    63437: "8223d9a035e35953abf847fbc9c5beb3c2d0a731ebe1308ee2e557e294840b19",
    63438: "25a4c57cf8f6825a686e5f32edc55848c45a1c7fb854befc8b134466d58c0711",
    63439: "bb16f6bf4b91fd1dde53f20f94bb2b1f97e5042602f3bc4f01d44971c33bfbd7",
}
EXTRA = {63435: 81001, 63436: 70003, 63437: 79007, 63438: 87011, 63439: 83021}
PLANS = {
    63430: ([6], 5276, 3278, [6480]),
    63431: ([12], 5276, 3278, [6480]),
    63432: ([6, 12], 7474, 6556, [6480, 6480]),
    63433: ([0, 6], 7400, 6374, [5832, 6480]),
    63434: ([0, 6, 12], 3160, 3160, [1836, 2160, 2160]),
    63435: ([3], 5492, 5492, [6480]),
    63436: ([0], 140, 86, [162]),
    63437: ([12], 5276, 3278, [6480]),
    63438: ([0, 12], 7400, 6374, [5832, 6480]),
    63439: ([6], 5276, 3278, [6480]),
}


def load(seed):
    raw = lzma.decompress((HERE / f"{seed}.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA[seed]
    data = json.loads(raw)
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["options"] == dict(level=0, seed=seed, placement=1, stock=1,
                                   reverse_priority=bool(seed % 2))
    assert data["sources"] == PLANS[seed][0] and data["extra"] == EXTRA.get(seed, 72000)
    return data


def solve(matrix, rhs):
    rows = [list(map(F, [*row, v])) for row, v in zip(matrix, rhs, strict=True)]
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot > 0
        rows[i] = [x/pivot for x in row]
        for j, other in enumerate(rows):
            if i != j and other[i]:
                rows[j] = [x-other[i]*y for x, y in zip(other, rows[i], strict=True)]
    return [row[-1] for row in rows]


def predict(graph, sources):
    passive = [i for i in range(len(graph)) if i not in sources]
    w = solve([[3*int(i == j)-graph[i].count(j) for j in passive] for i in passive],
              [sum(v in sources for v in graph[i]) for i in passive])
    period = lcm(*(x.denominator for x in w))
    turns = dict(zip(passive, (int(x*period) for x in w), strict=True))
    turns.update(dict.fromkeys(sources, period))
    assert min(turns.values()) > 0
    credits = [sum(turns.get(v, 0) for v in row) for row in graph]
    assert all(3*turns[v] == credits[v] for v in passive)
    return period, turns, credits


def local(cal):
    c = 3
    doors = cal["graph"][c]
    probes = {t["source"]: A["local"](cal, t, c) for t in cal["trials"]
              if t["source"] in [c, *doors]}
    return C["calibrate"](c, 6, doors, probes)


def from_one_book(j, sources):
    prices = solve([[j[i, k] for k in sources] for i in sources], [1]*len(sources))
    return prices, {u: sum(j[u, s]*x for s, x in zip(sources, prices, strict=True))
                    for u in (3, 6, 12, 0)}


def intervals(raw, slot, skip, width):
    """Stop only on the indicated local credits. No source entry or service needed."""
    codes = raw.translate(A["CODE"])
    cuts = []
    remaining = skip
    for pos, x in enumerate(codes):
        if x == 3+slot:
            remaining -= 1
            if remaining == 0:
                cuts.append(pos)
                if len(cuts) == 3:
                    break
                remaining = width
    i, j, k = cuts
    return raw[i:j], raw[j:k]


def survey(data, words, turns, credits, skip):
    count = same = labels = right = 0
    for v, raw in enumerate(words):
        row = data["intake"][v]
        target = [turns[v]]*3 + [turns.get(u, 0) for u in row]
        assert sum(target[3:]) == credits[v]
        for slot, u in enumerate(row):
            if u < 0:
                continue
            left, right_word = intervals(raw, slot, skip, turns[u])
            count += 1
            labels += left == right_word
            a, b = [w.translate(A["CODE"]) for w in (left, right_word)]
            same += a == b
            right += all([w.count(q) for q in range(6)] == target for w in (a, b))
    return count, same, labels, right


def onset(data, words, turns, period):
    # Reconstruct passive cumulative issue counts, indexed by full source turns.
    # This layer of the calculation audits the recurrence premise only.
    graph, sources = data["graph"], data["sources"]
    routes = [[] for _ in graph]
    for v, word in enumerate(words):
        first = next(x % 8 for x in word if x % 8 < 3)
        for door, u in enumerate(graph[v]):
            if u < len(graph):
                routes[u].append((v, (first-door+2) % 3))
    assert all(u % 2 == sources[0] % 2 for u in sources)
    x = [0]*len(graph)
    earlier = []
    for t in range(period+257):
        if t:
            for lane in (sources[0] % 2, 1-sources[0] % 2):
                for v in range(lane, len(graph), 2):
                    x[v] = 3*t if v in sources else sum((x[u]+r)//3 for u, r in routes[v])
        if t <= 256:
            earlier.append(x[:])
        if t >= period and all(x[i]-earlier[t-period][i] == 3*turns[i] for i in range(len(graph))):
            return t-period
    return None


def check():
    cal = A["load"](63427)
    j = local(cal)
    for seed, (s, n, p, spend) in PLANS.items():
        data = load(seed)
        assert data["names"] == cal["names"] and data["graph"] == cal["graph"]
        words = A["tape"](data)
        A["match"](data, words, deposits=dict.fromkeys(s, data["extra"]))
        period, turns, credits = predict(data["graph"], s)
        assert (period, turns[3]) == (n, p)
        assert [3*period-credits[x] for x in s] == spend
        prices, rates = from_one_book(j, s)
        assert [x*n for x in prices] == spend
        assert all(rates[u]*n == turns[u] for u in rates)
        start = onset(data, words, turns, n)
        early = survey(data, words, turns, credits, 1)
        later = survey(data, words, turns, credits, 257)
        assert start is not None and start <= 256
        # From onset, one more period covers even the slowest first cut.
        # Cover the second right endpoint without using any returns as supply.
        assert start+(3+256//min(turns.values()))*n <= data["extra"]//3
        # Even the 17,257th local issue on door zero occurs during full supply.
        # Each later period can lower a source balance only by its net spend.
        assert 3*(start+1)+((17257+p-1)//p)*max(spend) <= data["extra"]
        assert later == (108, 108, 108, 108)
        assert early[1] < early[0]
        print(seed, start, early, later, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
