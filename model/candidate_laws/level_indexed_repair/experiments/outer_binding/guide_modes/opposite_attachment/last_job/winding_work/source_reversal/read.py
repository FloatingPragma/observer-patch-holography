"""Read the six priced tasks, the single free job and both detector controls."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
JOB = run_path(str(HERE.parents[1] / "read.py"))
WIND = run_path(str(HERE.parent / "read.py"))
BUYER, SPARE, DUMMY = 195, 203, 6400
FACE = (419, 482, 555, 632, 559, 486)
ENDS = {874: (3598, 3415), 878: (2232, 2093)}


def load(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def issue(u, chart, stock, hands, sink, words):
    """Pay through the seller's current door and record both signed entries."""
    w = hands[u]
    assert stock[u] >= 2 and 0 <= w < 3
    v = chart[u][0][w]
    words[u].append(w)
    stock[u] -= 1
    stock[v] += 1
    hands[u] = (w + 1) % 3
    if v != sink:
        words[v].append(3 + chart[v][1].index(u))
    return v


def track(raw, start, chart, stock, hands, sink, stop=None):
    assert stock[start] == 2
    assert all(n <= 1 for u, n in stock.items() if u not in (start, sink))
    words = defaultdict(bytearray)
    path = [start]
    while path[-1] != sink and path[-1] != stop and stock[path[-1]] == 2:
        path.append(issue(path[-1], chart, stock, hands, sink, words))
    assert JOB["decode"](raw) == words
    assert all(n <= 1 for u, n in stock.items() if u not in (stop, sink))
    return path


def quote(cut, ends, chart, stock, hands):
    assert set(map(int, cut["ends"])) == set(ends)
    for u in ends:
        JOB["sale"](cut["ends"][str(u)], u, chart, stock.copy(), hands.copy(), 1)
    (pair,) = WIND["prices"]({"sales": cut["sellers"]}, [FACE], chart, stock, hands)
    return pair[0] - pair[1]


def probe(raw, dose, advanced, forward, release, chart, stock, hands, sink):
    assert stock[421] == 1
    stock[421] += 1
    route = track(raw["free"], 421, chart, stock.copy(), hands.copy(), sink)
    passage = track(raw["gated"], 421, chart, stock, hands, sink, stop=559)
    if 559 in route:
        assert passage == route[: route.index(559) + 1]
    else:
        assert passage == route
    if release:
        expected = {
            (874, False): (32, sink),
            (874, True): (30, sink),
            (878, False): (91, 44),
            (878, True): (40, 575),
        }
        assert (len(route) - 1, route[-1]) == expected[dose, advanced]
        assert route.count(559) == int(not advanced)
        spare_visits = [j for j, u in enumerate(route) if u == SPARE]
        assert spare_visits == ([] if dose == 874 else ([28] if advanced else [30, 32]))
        if (dose, advanced) == (878, False):
            assert route[42] == 303 and 575 not in route
        if advanced:
            assert route[:3] == [421, 486, 421]
        else:
            assert route[:5] == [421, 486, 559, 486, 421]
    else:
        count = 107 if dose == 874 else 373
        assert (len(route) - 1, route[-1]) == (count + forward, ENDS[dose][forward])
        assert route[:4] == [421, 486, 559, 636]
    mark = defaultdict(bytearray)
    stock[636] += 3
    stops = [issue(636, chart, stock, hands, sink, mark) for _ in range(3)]
    assert set(stops) == set(chart[636][0]) and 559 in stops
    assert JOB["decode"](raw["notice"]) == mark
    JOB["sale"](raw["basket"], 559, chart, stock.copy(), hands.copy(), 3)
    sale = defaultdict(bytearray)
    allowed = 0
    while stock[559] >= 2:
        issue(559, chart, stock, hands, sink, sale)
        allowed += 1
    hit = 559 in passage
    assert raw["accepted"] == allowed == 1 + hit
    assert raw["basket"]["fresh"] == ([0, 0, 1] if hit else [0, 1, 1])
    assert JOB["decode"](raw["sale"]) == sale
    return route


def trial(row, dose, advanced, forward, release, base, initial, chart, sink):
    stock, hands = base.copy(), initial.copy()
    alignment = defaultdict(bytearray)
    for u in [BUYER] * 3 + [BUYER if advanced else SPARE]:
        stock[u] += 1
        recipient = issue(u, chart, stock, hands, sink, alignment)
        stock[recipient] -= 1
        stock[sink] += 1
    assert JOB["decode"](row["alignment"]) == alignment
    assert all(stock[u] == base[u] for u in stock if u != sink)
    ends = ENDS[dose]
    fill = ends[0] if forward else DUMMY
    assert stock[fill] == 0
    stock[fill] += 1
    assert quote(row["opening"], ends, chart, stock, hands) == -3
    assert [row["opening"]["ends"][str(u)]["fresh"] for u in ends] == [
        [2 - forward],
        [2],
    ]
    if release:
        path = track(row["flight"], BUYER, chart, stock, hands, sink)
        length = {874: (159, 115), 878: (575, 473)}[dose][advanced] + forward
        assert (len(path) - 1, path[-1]) == (length, ends[forward])
        assert SPARE not in path
    else:
        assert not row["flight"] and stock[BUYER] == 2
        stock[BUYER] -= 1
        stock[sink] += 1
        path = [BUYER]
    contrast = quote(row["closed"], ends, chart, stock, hands)
    delta = contrast + 3
    assert delta == ((6 if advanced else -6) if release else 0)
    flow = Counter(pairwise(path))
    assert delta == -3 * sum(
        flow[u, v] - flow[v, u] for u, v in WIND["oriented_edges"](FACE)
    )
    assert [row["closed"]["ends"][str(u)]["fresh"] for u in ends] == [
        [1 if (forward or release) else 2],
        [1 if (forward and release) else 2],
    ]
    final = stock.copy()
    route = probe(
        row["probe"], dose, advanced, forward, release, chart, stock, hands, sink
    )
    return path, final, route


def joined(row):
    before, after = row["alignment"], row["flight"]
    return {
        int(u): before.get(u, "") + after.get(u, "")
        for u in before.keys() | after.keys()
    }


def main():
    data = load(HERE / "books.json.gz")
    base = load(HERE.parents[1] / "level202.json.gz")
    guide = load(HERE.parents[3] / "level202.json.gz")
    late = load(HERE.parents[2] / "late.json")["202"]
    chart = {int(u): v for u, v in data["chart"].items()}
    initial = dict(zip(guide["sites"], late["hands"][:-1], strict=True))
    for u, d in base["chart"].items():
        assert initial.get(int(u), 0) == d[2]
        if int(u) in chart:
            assert chart[int(u)] == d[:2]
    hands0 = {u: initial.get(u, 0) for u in chart}
    sink = data["sink"]
    assert (data["source"], sink) == (base["source"], base["sink"])
    assert set(map(int, data["preparations"])) == set(ENDS)
    assert len(data["cases"]) == 16
    for dose in ENDS:
        stock = Counter(base["residents"])
        stock[data["source"]] += dose
        hands = hands0.copy()
        JOB["balances"](
            JOB["decode"](data["preparations"][str(dose)]), chart, stock, hands, sink
        )
        assert stock[BUYER] == 2 and all(v <= 1 for u, v in stock.items() if u != BUYER)
        cases, results = {}, {}
        for a, f, r in product((0, 1), repeat=3):
            row = data["cases"][f"{dose}/{a}/{f}/{r}"]
            cases[a, f, r] = row
            results[a, f, r] = trial(row, dose, a, f, r, stock, hands, chart, sink)
        for a in (0, 1):
            assert cases[a, 0, 1]["probe"] == cases[a, 1, 1]["probe"]
            assert results[a, 1, 1][0] == results[a, 0, 1][0] + [ENDS[dose][1]]
        for f in (0, 1):
            p, q = (results[a, f, 1][0] for a in (0, 1))
            assert results[0, f, 1][1] == results[1, f, 1][1]
            assert cases[0, f, 1]["closed"]["ends"] == cases[1, f, 1]["closed"]["ends"]
            assert cases[0, f, 0]["probe"] == cases[1, f, 0]["probe"]
            n = 0
            for u, v in zip(reversed(p), reversed(q)):
                if u != v:
                    break
                n += 1
            tail = n - 1
            assert tail == (105 if dose == 874 else 157) + f
            x, y = (joined(cases[a, f, 1]) for a in (0, 1))
            changed = {u for u in x.keys() | y.keys() if x.get(u, "") != y.get(u, "")}
            assert {BUYER, SPARE} <= changed and changed.isdisjoint(ENDS[dose])
            assert len(changed) == (39 if dose == 874 else 67)
            print(
                dose,
                "forward",
                f,
                "different station books",
                len(changed),
                "common final transfers",
                tail,
            )
    print(
        "878 original probe forecast missed: 91 transfers to 44 measured; 42 to 575 registered."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
