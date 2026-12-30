"""Reconstruct the two continuations directly from paid contacts and the common opening."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
TEST = run_path(str(PARENT / "read.py"))
OLD = TEST["LOCAL"]
K = TEST["CATCH"]
DRIVE = 1924
N = 6
TRIPLES = TEST["TRIPLES"]
GUIDE = {2019: (2040, 1838), 1991: (1988, 1624), 1975: (1972, 2022)}
EXPECTED = {(1569, 1571): 0, (1573, 1571): 3, (1569, 1573): 6}


def read(name):
    return {
        int(u): r
        for u, r in json.loads(gzip.decompress((HERE / name).read_bytes())).items()
    }


def one_word(graph, u, v):
    return (
        248 + graph[u].index(v),
        251 + sorted(x for x in graph[v] if x in graph).index(u),
    )


def run(graph, opening, inputs, pages):
    # Each new grant is even, and a lone later release can wait one idle lane.
    todo = Counter(inputs)
    words = defaultdict(bytearray)
    sinks = 0
    lane = 0
    while todo:
        pending = []
        for u, n in list(todo.items()):
            if u % 2 != lane:
                continue
            for _ in range(min(n, 3)):
                k = opening[u]
                opening[u] = (k + 1) % 3
                v = graph[u][k]
                words[u].append(248 + k)
                todo[u] -= 1
                if v in graph:
                    pending.append((u, v))
                else:
                    sinks += 1
            if not todo[u]:
                del todo[u]
        for u, v in sorted(pending):
            words[v].append(one_word(graph, u, v)[1])
            todo[v] += 1
        lane = 1 - lane
    assert sinks == len(inputs)
    assert {str(u): raw.hex() for u, raw in words.items()} == pages
    return bytes(words[K])


def who(graph, local):
    order = sorted(graph[K])
    return tuple(order[v % 8 - 3] for v in local if v % 8 >= 3)


def initial(graph, base, case, donor, q):
    path, dates, *_ = OLD["flight"](case, q)
    n = case["through"]
    assert (
        path[0] == donor
        and path[n - 1 : n + 1] == [1571, K]
        and dates[n - 1] == (2322, 2320)
    )
    assert n % 2 == 0 and DRIVE not in path[: n + 1]
    counts = Counter(path[:n])
    opening = base.copy()
    for u, k in counts.items():
        assert case["books"][str(u)][0] == opening[u]
        opening[u] = (opening[u] + k) % 3
    assert opening[K] == 1 and opening[DRIVE] == 0
    return opening


def audited_turns(arm, opening, graph, case, key, meter):
    assert len(arm["controls"]) == 2
    delta = [0] * len(meter)
    for turn, (u, v) in zip(
        arm["controls"], [(294, 289), (key, GUIDE[key][0])], strict=True
    ):
        assert not set(map(str, (u, v))) & case["books"].keys()
        assert (turn["u"], turn["v"]) == (u, v) and graph[u][opening[u]] == v
        assert min(turn["issue"], turn["receipt"]) > 0
        i, j = one_word(graph, u, v)
        assert turn["words"] == {str(u): f"{i:02x}", str(v): f"{j:02x}"}
        opening[u] = (opening[u] + 1) % 3
        for n, w in enumerate(meter):
            delta[n] += w[u] - w[v]
    assert all(x % 9 == 0 for x in delta)


def check_end(case, arm, word):
    old, new = case["cut"]["record"], arm["end"]["record"]
    assert (old["stock"], new["stock"]) == (2, 1)
    assert old["credit"] == 2320 and old["debit"] == 2322
    assert new["credit"] == 2330 and new["debit"] == 2333
    assert sum(x % 8 >= 3 for x in word) == 10 and len(word) == 21
    assert new["hand"] == (old["hand"] + 11) % 3
    assert all(new[k] == old[k] for k in ("labels", "pages"))
    assert new["marks"] == [2655, 2668]


def directed(chart, pages):
    """Every local issue, including those into collection."""
    return Counter(
        (int(site), chart[int(site)][word % 8])
        for site, book in pages.items()
        for word in bytes.fromhex(book)
        if word % 8 < 3
    )


def phase(edges, meter):
    return tuple(
        sum(n * (w[u] - w.get(v, 0)) for (u, v), n in edges.items()) % 9 for w in meter
    )


def account(chart, old, q, digit, now, later, meter):
    path, *_ = OLD["flight"](old, q)
    n = old["through"]
    earlier = Counter(zip(path[:n], path[1 : n + 1], strict=True))
    both = directed(chart, now["released"])
    drive = directed(chart, later["paused"])
    release = directed(chart, later["released"])
    assert both == drive + release
    held = tuple(w[K] for w in meter)
    assert phase(earlier, meter) == tuple((digit - x) % 9 for x in held)
    assert phase(drive, meter) == (6,) * 9
    assert phase(release, meter) == held
    assert phase(both, meter) == tuple((x + 6) % 9 for x in held)
    assert phase(earlier + both, meter) == ((digit + 6) % 9,) * 9


def main():
    lab = run_path(str(PARENT.parents[1] / "far_flight.py"))["LAB"]
    chart = lab["levels"]()
    serial = json.loads(gzip.decompress((lab["HERE"] / "flights.json.gz").read_bytes()))
    base = lab["unpack"](serial, "start", "<i")
    q, _ = TEST["OLD"]["chart"]()
    meter = [w for a, w in TEST["meters"](q)]
    assert len(meter) == 9
    assert TEST["distances"](q)[DRIVE] == 2
    assert [w[K] for w in meter] == [7] * 3 + [1] * 3 + [4] * 3
    assert [w[DRIVE] for w in meter] == [4] * 3 + [7] * 3 + [1] * 3
    _, old = TEST["load"]("triples")
    data = read("books.json.gz")
    guides = read("guide.json.gz")
    assert set(guides) == set(GUIDE)
    assert set(data) == set(old) == set(sum(TRIPLES.values(), []))
    common = set()
    delayed = set()
    readings = []
    for n, donors in TRIPLES.items():
        row = []
        for u, fine in zip(donors, (0, 3, 6), strict=True):
            assert old[u]["through"] == n and all(w[u] == fine for w in meter)
            h = initial(chart, base, old[u], u, q)
            now, later = data[u]["now"], data[u]["later"]
            h2 = h.copy()
            signal = run(chart, h, [K] + [DRIVE] * N, now["released"])
            idle = run(chart, h2, [DRIVE] * N, later["paused"])
            lone = run(chart, h2, [K], later["released"])
            assert h == h2
            account(chart, old[u], q, fine, now, later, meter)
            assert len(who(chart, idle)) >= 6
            common.add(who(chart, idle)[:6])
            check_end(old[u], now, signal)
            check_end(old[u], later, idle + lone)
            assert Counter(signal) == Counter(idle + lone)
            if n == 106:
                delayed.add(idle + lone)
            receipted = who(chart, signal)
            assert receipted[:4] == (1571, 1569, 1571, 1573)
            pair = receipted[4:6]
            row.append(EXPECTED[pair])
            print(n, u, fine, "credits 2325 and 2326", pair, "inferred", EXPECTED[pair])
        readings.append(row)
    assert readings == [[0, 3, 6], [3, 0, 3], [6, 3, 3]]
    assert common == {(1571, 1573, 1569, 1571, 1573, 1569)}
    assert len(delayed) == 2
    # Cross-group indistinguishability uses both complete reports at 1574.
    # The outside donor and earlier flight length stay hidden.
    tied = (500, 6086, 496)
    for u, fine in zip(tied, (0, 3, 6), strict=True):
        assert all(w[u] == fine for w in meter)
        assert old[u]["cut"] == old[500]["cut"]
        for mode in ("now", "later"):
            inquiry = data[u][mode]
            standard = data[500][mode]
            assert inquiry["end"] == standard["end"]
            for part in ("paused", "released") if mode == "later" else ("released",):
                assert inquiry[part][str(K)] == standard[part][str(K)]
    print("Equal 1574 reports across both inquiry orders for digits 0, 3, 6:", tied)
    for key, arm in guides.items():
        oldcase = old[1838]
        h = initial(chart, base, oldcase, 1838, q)
        audited_turns(arm, h, chart, oldcase, key, meter)
        signal = run(chart, h, [K] + [DRIVE] * N, arm["released"])
        check_end(oldcase, arm, signal)
        assert phase(directed(chart, arm["released"]), meter) == tuple(
            (w[K] + 6) % 9 for w in meter
        )
        ref = data[GUIDE[key][1]]["now"]
        assert arm["end"] == ref["end"] and signal.hex() == ref["released"][str(K)]
        print(
            "Donor 1838 with guide",
            key,
            "reproduces the complete 1574 report for",
            GUIDE[key][1],
        )


if __name__ == "__main__":
    assert __debug__
    main()
