"""Reconstruct clocked paths and the spatial comparison from the sellers' paid receipts."""

from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[2]
READ_PATHS = run_path(str(STATIC / "read.py"))["read_archive"]
PORTS = range(6)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def chart(raw, reverse):
    sites = raw["sites"]
    table = []
    for u in sites:
        pay, incoming = raw["chart"][str(u)]
        table.append(
            [
                [sites.index(w) if w in sites else None for w in row]
                for row in (pay, incoming)
            ]
        )
    if reverse:
        table[0][1].reverse()
    return table


def observe(archive, table):
    """Match both ends. The source counts actual motor receipts before each departure."""
    paid, heard, science, dates = Counter(), Counter(), defaultdict(list), []
    ticks = len(archive["turns"])
    retirement = archive["retired"]
    assert len(retirement) == 3 * ticks
    for i, (v, c, d, stock, sink) in enumerate(retirement):
        assert sink == i and stock >= 1 and v in (0, 12, 13)
        prefix = bytes.fromhex(archive["pages"][str(v)])[: c + d]
        assert len(prefix) == c + d and sum(w >= 3 for w in prefix) == c
    for uid, tape in archive["pages"].items():
        u = int(uid)
        previous_ticks = 0
        for w in bytes.fromhex(tape):
            assert w < 6
            if w < 3:
                v = table[u][0][w]
                paid[u, v] += 1
                if u == 6 and v in (0, 12, 13) and paid[u, v] <= ticks:
                    continue
                science[u].append(("out", v))
                if u == 0:
                    dates.append(previous_ticks)
            else:
                v = table[u][1][w - 3]
                heard[v, u] += 1
                if v == 6 and u in (0, 12, 13) and heard[v, u] <= ticks:
                    previous_ticks += 1
                    continue
                science[u].append(("in", v))
    assert paid == heard
    assert all(paid[6, u] == ticks for u in (0, 12, 13))
    assert dates == [archive["dates"][str(i)] for i in range(len(dates))]
    return science, dates


def notes(path):
    out = defaultdict(list)
    for u, v in zip(path, path[1:]):
        out[u].append(("out", v))
        out[v].append(("in", u))
    return out


def prices(row, table):
    result = []
    for u, menu in enumerate(row):
        assert len(menu) == 3
        costs = {}
        k = menu[0][0]
        assert k == (0 if u == 0 else 1)
        for idx, (price, v, out, inc, d, c) in enumerate(menu):
            assert table[u][0][out] == v and table[v][1][inc - 3] == u and 3 <= inc < 6
            assert d == menu[0][-2] + idx and c >= 1 and price == k + idx
            costs[v] = price
        assert len(costs) == 3
        result.append(costs[(u - 1) % 6] - costs[(u + 1) % 6])
    assert len(result) == 6
    return result


def predicted_work(path):
    """At each issue the two unchosen door ranks fall by one; the chosen rank rises by two."""
    out = Counter(zip(path, path[1:]))
    return tuple(3 * (out[u, (u - 1) % 6] - out[u, (u + 1) % 6]) for u in PORTS)


def determinant(m):
    return sum(
        (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])
        * m[0][p[0]]
        * m[1][p[1]]
        * m[2][p[2]]
        * m[3][p[3]]
        for p in permutations(range(4))
    )


def analyze(level):
    file = "books.json.gz" if level == 202 else "small.json.gz"
    original = load(STATIC / file)
    paths = READ_PATHS(file)[0]["far/0"]
    data = load(HERE / f"level{level}.json.gz")
    expected = {}
    for j, path in enumerate(paths):
        returns = [i for i, u in enumerate(path) if u == 0]
        for k, (a, b) in enumerate(zip(returns, returns[1:])):
            if b - a == 6 and 6 not in path[: b + 1]:
                expected[j, k] = (a, b)
    profiles, held = {}, {}
    for key, shot in data.items():
        js, mode = key.split("/")
        table = chart(original, mode == "reversed")
        tape, dates = observe(shot, table)
        if js == "dark":
            assert (
                not tape
                and not dates
                and not shot["gates"]
                and len(shot["turns"]) == 20
            )
            continue
        j = int(js)
        path = paths[j]
        chosen = [k for i, k in expected if i == j]
        last = expected[j, max(chosen)][1]
        assert tape == notes(path[: last + 2])
        used = set()
        for k in chosen:
            a, b = expected[j, k]
            endpoints = []
            for n in (k, k + 1):
                g = shot["gates"][str(n)]
                assert g["clock"] == dates[n] + n
                endpoints.append(prices(g["prices"], table))
                used.add(str(n))
            measured = tuple(new - old for new, old in zip(endpoints[1], endpoints[0]))
            assert measured == predicted_work(path[a : b + 1])
            assert dates[k + 1] - dates[k] == 3
            assert profiles.setdefault((j, k), measured) == measured
            if j not in (85, 161):
                held[j, k] = measured
        assert used == set(shot["gates"])
    assert set(profiles) == set(expected) and len(held) == 58 and len(expected) == 60
    assert len({j for j, _ in profiles}) == 52
    assert {
        int(k.split("/")[0])
        for k in data
        if k.endswith("/reversed") and not k.startswith("dark")
    } == {0, 22, 73, 85, 152, 161}
    patterns = [
        (3, 3, 3, 3, 3, 3),
        (-3, -3, -3, -3, -3, -3),
        (3, 0, 0, -3, 0, 0),
        (-3, 0, 3, 0, 0, 0),
        (3, 0, 0, 0, -3, 0),
    ]
    counts = Counter(profiles.values())
    assert [counts[p] for p in patterns] == [8, 18, 16, 12, 6]
    # Optical templates and per-seller zeros may be unknown. Take differences
    # from the first profile and restrict to four actually commissioned sellers.
    minor = [[p[i] - patterns[0][i] for i in range(4)] for p in patterns[1:]]
    det = determinant(minor)
    assert det == 162 and set(held.values()) == set(patterns)
    assert profiles[85, 1] == patterns[1] and profiles[161, 0] == patterns[2]
    # Commission only on the first half of the original 770 openings. Look for
    # the first adjacent pair away from the motor that separates its readings.
    train = [v for (j, _), v in profiles.items() if j < 385]
    test = [v for (j, _), v in profiles.items() if j >= 385]
    assert len(train) == 27 and len(test) == 33

    def lookup(sites):
        keys = {tuple(v[i] for i in sites) for v in train}
        if len(keys) == len(set(train)):
            return {tuple(v[i] for i in sites): v for v in train}

    assert all(lookup((i,)) is None for i in PORTS)
    winner = next((i, i + 1) for i in range(1, 5) if lookup((i, i + 1)))
    assert winner == (2, 3)
    fitted = lookup(winner)
    assert all(fitted[v[2:4]] == v for v in test) and set(test) == set(train)
    return dict(
        eligible=len(profiles),
        commissioned=len(train),
        twoSellerTests=len(test),
        held=len(held),
        counts=[counts[p] for p in patterns],
        minor=det,
        example85=profiles[85, 1],
        example161=profiles[161, 0],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the records.")
    summary = analyze(202)
    assert summary == analyze(1)
    print(summary)
