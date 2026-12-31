"""Audit the source projection, free reference arms and input cost of the comparator."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
OLD = HERE.parents[2] / ("source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/"
                         "nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/"
                         "same_flight_prices/work_chart/turnaround/interval_clocks/carried_source")

# Local entries at 12. Positive addresses pay 12. The other entries are its issues.
EARLY = [27, -5, 27, -25, 5, -27]
MATCH = [27, -5, 5, 27, -25, -27]
LATE = [27, -5, 5, -25, 27, -27]


def entries(chart, books, u):
    out, inc = chart[u]
    assert 0 not in out and 0 not in inc
    return [(-out[j] if j < 3 else inc[j-3]) for j in bytes.fromhex(books[str(u)])]


def tickets(chart, books):
    out, inc = defaultdict(list), defaultdict(list)
    for k, tape in books.items():
        u = int(k)
        for i, j in enumerate(bytes.fromhex(tape)):
            assert 0 <= j < 6
            if j < 3:
                v = chart[u][0][j]
                if v != -1:
                    out[u, v].append(i)
            else:
                inc[chart[u][1][j-3], u].append(i)
    assert out.keys() == inc.keys()
    return {e: list(zip(out[e], inc[e], strict=True)) for e in out}


def preserve(index, path):
    """Minimum feasible ordinal at each edge leaves all future options open."""
    cut = defaultdict(lambda: -1)
    for count, (u, v) in enumerate(zip(path, path[1:])):
        pair = next(((a, b) for a, b in index.get((u, v), ())
                     if a > cut[u] and b > cut[v]), None)
        if pair is None:
            return count
        cut[u], cut[v] = pair
    return len(path)-1


def familiar(chart, panel, route, original):
    results = Counter()
    paths, heads = {}, {}
    for key, trial in panel.items():
        u = int(key)
        paths[u] = R["follow"](chart, trial["purchase"], u)
        heads[u] = chart[u][0].index(paths[u][1])
        clean = not set(trial["purchase"]).intersection(original)
        joint = trial["double"]
        preserved = preserve(tickets(chart, joint), route)
        assert clean == (trial["single"] == original) == (preserved == 32)
        late = entries(chart, joint, 12)[:6] == LATE
        assert not clean or late
        results[clean, late] += 1
    assert len(panel) == 146
    assert results == {(True, True): 71, (False, False): 55, (False, True): 20}
    assert all(set(path[:-1]) <= heads.keys() | set(route) for path in paths.values())
    print("Ordinary additions, untouched and late", results)
    return paths, heads


def certificate(chart, heads, protected):
    """Exclude an eleven-transfer separate reference after any clean ordinary funding."""
    def contact(u, j):
        return chart[u][0][(heads[u]+j) % 3]

    # Forced lower bounds on issue counts if 31 activates its second exit.
    assert [contact(31, j) for j in (0, 1)] == [46, 50]
    chain = [50, 77, 50, 73, 102, 139, 102, 137, 102, 73, 48, 29, 16, 33, 16, 7]
    used = Counter()
    for u, v in zip(chain, chain[1:]):
        assert contact(u, used[u]) == v
        used[u] += 1
    assert chain[-1] in protected
    assert [contact(u, 0) for u in (46, 71, 96)] == [31, 46, 71]
    assert contact(46, 1) == contact(44, 1) == 27 and contact(69, 1) == 96
    assert 27 in protected

    # A ten-edge closed walk through 27 stays within five contacts of 27.
    distance = {27: 0}
    for r in range(5):
        for u in list(distance):
            if distance[u] == r:
                for v in chart[u][0]:
                    assert u in chart[v][0]
                    distance.setdefault(v, r+1)
    assert len(distance) == 46 and set(distance) <= protected | heads.keys()
    assert chart[27][0] == [44, 46, 12]

    def can_return(path, starts):
        u = path[-1]
        left = 11-len(path)
        if u not in distance or distance[u] > left or u == 12:
            return False
        if not left:
            return u == 27 and path.count(27) == 3
        # The first issue to 12 has already left. At every unconstrained
        # address even noncyclic choices are allowed in this upper test.
        if u == 27:
            choices = [chart[u][0][(path.count(u)-1) % 3]]
        elif u in starts:
            choices = [contact(u, starts[u]+path.count(u)-1)]
        else:
            choices = chart[u][0]
        return any(can_return(path+[v], starts) for v in choices)

    for x, y in product(range(2), repeat=2):
        assert not can_return([27], {44: x, 69: y, 46: 0, 31: 0, 71: 0, 96: 0})


def options(chart, heads, paths, route):
    """Stop each recorded purchase on its first visit to the proposed vacancy."""
    count = Counter()
    hits = []
    for dest, flight in paths.items():
        seen = set()
        hand = dict(heads)
        for i, u in enumerate(flight):
            if u not in heads:
                break
            if u not in seen and i:
                count["balanced and clean"] += 1
                projected = hand.copy()
                projected[27] = 0  # second exit after paying 12
                ref = [27]
                for _ in range(11):
                    w = ref[-1]
                    if w not in projected:
                        break
                    ref.append(chart[w][0][projected[w]])
                    projected[w] = (projected[w]+1) % 3
                if len(ref) == 12 and ref[-2:] == [27, 12]:
                    assert not set(ref[1:-1]).intersection(route[1:11])
                    hits.append((u, dest, i, ref))
            seen.add(u)
            if i+1 < len(flight):
                assert chart[u][0][hand[u]] == flight[i+1]
                hand[u] = (hand[u]+1) % 3
    assert count == {"balanced and clean": 783}
    assert hits == [(31, 69, 28, [27, 44, 69, 96, 71, 96, 69, 44, 27, 46, 27, 12])]
    print(count, "matches", hits)


def compare_moves(chart, cases, route, original, paths):
    for dest, trip, first, length, prefix in (
        (44, [44, 27], EARLY, 29, 11),
        (69, [44, 69, 96, 71, 96, 69, 44, 27], MATCH, 28, 32),
        (98, [44, 69, 98, 69, 96, 71, 96, 69, 44, 27], LATE, 27, 26),
    ):
        for dose in (1, 2):
            row = cases[f"{dest}/{dose}"]
            assert row["restored"] and row["sale"] == [27, 220, dose]
            assert [i for _, i, _ in row["move"]] == [208, {44: 146, 69: 92, 98: 51}[dest]]
            assert [(u, n) for u, _, n in row["move"]] == [(31, -1), (dest, 1)]
            assert set(row["setup"]).isdisjoint(original)
            path = R["follow"](chart, row["setup"], dest)
            assert path == paths[dest][:length+1] and path[-1] == 31 and 31 not in path[:-1]
            assert row["credits"] == [110, 160, 159, 0]
            live = row["books"]
            if dose == 1:
                assert live == original
                continue
            index = tickets(chart, live)
            assert entries(chart, live, 12)[:6] == first
            assert entries(chart, live, 207) == [162]
            assert sum(map(len, index.values())) == (67 if dest == 98 else 89)
            assert preserve(index, route) == prefix
            ref = [27] + trip + [46, 27, 12]
            assert preserve(index, ref) == len(ref)-1


def compare_mounted(chart, cases, route, original):
    for name, first, branch, expected in (
        ("short", EARLY, [44, 69, 44, 27, 46, 31, 46, 27], (13, 11)),
        ("match", MATCH, [44, 69, 96, 69, 44, 27, 46, 31, 46, 27], (32, 32)),
        ("long", LATE, [44, 69, 96, 69, 44, 27, 46, 71, 46, 31, 46, 27], (32, 32)),
        ("plain", LATE, [], (32, 32)),
    ):
        for guard in (0, 1):
            only = cases[f"{name}/{guard}/1"]
            joint = cases[f"{name}/{guard}/2"]
            assert only["books"] == original and only["paid"] == joint["paid"]
            assert only["actions"] == joint["actions"]
            bill = Counter((u, v) for (u, _, amount), v in joint["actions"] if amount == 1)
            assert sum(bill.values()) == len(joint["actions"])
            assert bill == Counter({e: len(pairs) for e, pairs in tickets(chart, joint["paid"]).items()})
            words = joint["books"]
            index = tickets(chart, words)
            assert entries(chart, words, 12)[:6] == first
            assert entries(chart, words, 207) == [162]
            assert preserve(index, route) == expected[guard]
            if branch:
                assert preserve(index, [27]+branch+[12]) == len(branch)+1


def main():
    source = R["load"](OLD / "books.json.gz",
                       "1b866acd06789f07675babac1b8bc92810d663d87589d4cbf7885a428c80637e")
    mounted = R["load"]("source_race.json.gz", "796e0a4563d38d524385d59238e1a5a7f155f936d4e44bf8b9f8c444050d93b9")
    ordinary = R["load"]("ordinary_source.json.gz", "97caea3356562f0530ef07bb5ff39be76323b2f6503244c970819e7742b1112d")
    moved = R["load"]("move.json.gz", "061dcd8d87d6f43fe3f807d28224cd3442d96e8e88d372ba24b3798800b3c451")
    chart = {}
    for trial in (ordinary, mounted, moved):
        for u, (doors, priority) in trial["chart"].items():
            pair = [[v if v != trial["sink"] else -1 for v in doors], priority]
            assert chart.setdefault(int(u), pair) == pair
    original = source["source"]
    route = R["follow"](chart, original, 27)
    assert len(route) == 33 and len(original) == 21 and route[-1] == 207
    assert route[:12] == [27, 12, 5, 0, 7, 0, 3, 10, 3, 0, 5, 12]
    assert set(ordinary["last"])-set(original) == set(ordinary["panel"])
    paths, heads = familiar(chart, ordinary["panel"], route, original)
    certificate(chart, heads, set(route))
    options(chart, heads, paths, route)
    compare_mounted(chart, mounted["cases"], route, original)
    compare_moves(chart, moved["cases"], route, original, paths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
