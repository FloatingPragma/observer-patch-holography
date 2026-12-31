"""Two-ended lower certificates on original flights and earned instruments."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "compare.py"))
R, N, K = C["R"], C["N"], C["K"]
OLD = C["OLD"].parent / "recurrence"
REC = run_path(str(OLD / "read.py"))
PRICES = (2, 12, 38, 92, 182, 316, 506, 756, 1082)


def distance(chart, n, k, radius):
    d = {n: 0, k: 0}
    for r in range(1, radius+1):
        for u in list(d):
            if d[u] == r-1:
                for v in chart[u][0]:
                    d.setdefault(v, r)
    return d


def minimum(chart, n, k, count):
    r = count-1
    d = distance(chart, n, k, r)
    cost = {}
    for u, depth in d.items():
        if depth:
            parents = sum(d.get(v, r+1) < depth for v in chart[u][0])
            cost[u] = 3*(r-depth) + parents
        else:
            cost[u] = 3*r + 1
    return cost


def verify_calls(chart, words, path, n, k, optimal):
    raw = {int(u): bytes.fromhex(b) for u, b in words.items()}
    out, inc = REC["times"](raw, chart, {})
    pairs = REC["complete_calls"](n, k, out, inc)
    calls = [i for i, link in enumerate(zip(path, path[1:]), 1) if link == (n, k)]
    replies = [i for i, link in enumerate(zip(path, path[1:]), 1) if link == (k, n)]
    ends = []
    for j, (a, b) in enumerate(pairs, 1):
        end = replies[b]
        assert calls[a] < end and (a+1 == len(calls) or end < calls[a+1])
        paid = Counter(path[:end])
        lower = minimum(chart, n, k, j)
        assert not (Counter(lower) - paid)
        if optimal:
            assert paid == lower and end == PRICES[j-1]
            assert out[n, k][a][1] == 3*(j-1)
            assert out[k, n][b][1] == inc[n, k][b][1] == 3*(j-1)+1
        ends.append(end)
    return ends


def complete():
    data = R["load"](OLD / "spheres.json.gz",
                     "db4ffbecda99211f14b5af181bf21d672a7ec8127fc0c4199628e72ad56c22d6")
    counts = Counter()
    for sphere in data.values():
        sink = sphere["sink"]
        chart = {u: [[v if v != sink else -1 for v in row], sphere["priority"][u]]
                 for u, row in enumerate(sphere["near"]) if u < sink and sphere["opening"][u]}
        for n in chart:
            words = sphere["trials"][f"{n}/1"]["books"]
            bare = {u: bytes(c % 8 for c in bytes.fromhex(t)).hex() for u, t in words.items()}
            path = R["follow"](chart, bare, n)
            assert path[-1] == -1
            R["periods"](path[1:-1])
            R["gaps"](R["local_clocks"](chart, bare), n)
            for k in chart[n][0]:
                if k != -1:
                    ends = verify_calls(chart, words, path, n, k, False)
                    counts[len(ends)] += 1
    assert counts == {0: 32, 1: 224, 2: 260, 3: 58, 4: 2}


def mounted(panel, old, recurrence, chart):
    dist = distance(chart, N, K, 9)
    assert dist[C["STOP"]] == 9
    runs = panel["runs"]
    assert set(runs) == {f"flight/0/{i}" for i in range(1, 10)} | {
        "blank/0/9", "local/0/9", f"flight/{N}/9"}
    assert runs["flight/0/2"]["books"] == recurrence["flight/both"]["books"]
    for key, row in runs.items():
        arm, hold, target = key.split("/")
        prior = old["runs"][f"{arm}/{hold}/1"]
        required = minimum(chart, N, K, int(target))
        assert sum(required.values()) == PRICES[int(target)-1]
        occupied = set(map(int, prior["residents"])) | set(required)
        assert len(occupied)-19 == (0, 2, 5, 11, 23, 36, 55, 77, 103)[int(target)-1]
        C["audit_setup"](chart, row, prior, occupied, True, dist, bond=required)
        active = arm != "blank" and hold == "0"
        path = C["read"](chart, row, active, False, dist, None)
        if active:
            ends = verify_calls(chart, row["books"], path, N, K, True)
            assert ends == list(PRICES[:int(target)])
            size = int(target)-1
            assert len(path)-1 == (7, 17, 42, 97, 188, 323, 514, 765, 1092)[size]
            assert sum(op == "turn" for op, _ in row["jobs"]) == (0, 7, 13, 22, 33, 53, 77, 77, 77)[size]
    base = runs["flight/0/9"]
    assert runs["local/0/9"]["books"] == base["books"]
    assert len(base["jobs"]) == 180
    assert set(panel["missing"]) == {str(u) for name, u in base["jobs"] if name == "fill"}
    ties = defaultdict(set)
    for absent, words in panel["missing"].items():
        path = R["follow"](chart, words, N)
        assert path[-1] == int(absent)
        assert all(int(absent) != u for u in path[:-1])
        ends = verify_calls(chart, words, path, N, K, True)
        depth = dist[int(absent)]
        assert len(ends) == depth
        assert R["local_clocks"](chart, words)[1][K, N] == list(range(1, 3*depth, 3))
        ties[words[str(N)], words[str(K)]].add(int(absent))
    assert len(ties) == 29 and max(map(len, ties.values())) == 12


def main():
    data = R["load"]("bond.json.gz", "528d173c1248b95cd4238e9143caff463e65e33235765082def9c3e8f5fa4fd1")
    original = R["load"](C["OLD"], "b7b09ce98c7d5ef7173ed5cda5cf52a6d9be223d9288f4e58347dd897e94ec3b")
    recurrence = R["load"](OLD / "books.json.gz",
                           "0ffd434871798fcb88726137efac9c1b17536c82bfe0bdfdde4c3692897897e5")
    charts = R["load"]("edge.json.gz", "cff2f3179f302868bcdf9b24dbd27b422aabef6dcfdd74cf6d39ce6312c0e9b3")
    assert set(data) == {"0", "1"}
    for mode, panel in data.items():
        key = f"3/{mode}/0"
        chart = {int(h): row for h, row in charts[mode]["chart"].items()}
        mounted(panel, original[key], recurrence[key], chart)
    complete()
    print("All nine minimum bills attained. All 103 missing residents located by layer.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
