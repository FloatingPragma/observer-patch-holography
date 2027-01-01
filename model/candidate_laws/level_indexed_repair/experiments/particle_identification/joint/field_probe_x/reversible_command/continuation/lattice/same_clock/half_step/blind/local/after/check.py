"""Local comparison first, then independent settlement on the recorded contact chart."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE.parents[1] / "strict.py"))
N, W, P, Z = 33358336, 32670721, 33363969, 33358343
BITS = ("00", "01", "10", "11")


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "4bb59c1cf0fe2992d751101232de5f65c36370d3a4cc7787fd329e5013dca04b"
    )
    return json.loads(raw)


def read_n(word):
    """N receives W then issues to W. Count subsequent issues before each reply."""
    w = bytes.fromhex(word)
    assert w[:2] == bytes((3, 2))
    issues = 0
    at = {}
    for c in w[2:]:
        if c < 3:
            assert c == issues % 3
            issues += 1
        else:
            sender = (W, Z, P)[c - 3]
            assert sender not in at
            at[sender] = issues
    assert set(at) == {W, P, Z}
    return at[P], at[Z]


def read_w(marks):
    """Only W's marks from N, up through W's third receipt."""
    assert marks[:2] == [1, 1]
    return marks[2]


def evidence(panel):
    runs = panel["records"]
    assert set(runs) == {s + "/" + u for s in BITS for u in ("PZ", "ZP")}
    result = {}
    for bits in BITS:
        row = runs[bits + "/PZ"]
        assert row == runs[bits + "/ZP"]
        result[bits] = {}
        for q in (6, 4):
            r = row["settled" + str(q)]
            assert r == row["issue" + str(q)]
            p, z = read_n(r["words"][str(N)])
            mark = read_w(r["w"])
            # A forecast by N from the number of early returns. With four units
            # and two late returns N needs both before sending again to W.
            forecast = 2 + int(p == 3) + int(z == 3)
            if q == 4 and forecast == 2:
                forecast = 4
            assert mark == forecast
            assert (p == z) == (mark != 3) == (bits[0] == bits[1])
            result[bits][q] = (p, z, mark)
        assert result[bits][6][:2] == tuple(3 if bit == "1" else 6 for bit in bits)
    for cut in ("settled", "issue"):
        for site, code in ((N, "n"), (W, "w")):
            assert (
                len(
                    {
                        (r[cut]["words"][str(site)], tuple(r[cut][code]))
                        for r in runs.values()
                    }
                )
                == 1
            )
        # Every individual pre-inquiry word has the same distribution under
        # the two equally weighted pairings. Missing entries mean empty books.
        for u in panel["chart"]:
            w = [runs[k + "/PZ"][cut]["words"].get(u, "") for k in BITS]
            assert sorted((w[0], w[3])) == sorted((w[1], w[2]))
    # Even after the query no individual signed word except N's differentiates
    # the ensembles. W's direct credit mark is additional information.
    for cut in ("settled6", "settled4"):
        for u in panel["chart"]:
            a, b, c, d = (runs[k + "/PZ"][cut]["words"].get(u, "") for k in BITS)
            assert (sorted((a, d)) != sorted((b, c))) == (int(u) == N)
    for i in (0, 1):
        a, b, c, d = (result[k][6][i] for k in BITS)
        assert sorted((a, d)) == sorted((b, c)) == [3, 6]
    return result


def replay(panel, direction, code, order, launch, size):
    """Pay in alternating lanes and reconstruct every transfer and carried mark."""
    graph = {int(u): v for u, v in panel["chart"].items()}
    assert graph[N] == [[P, Z, W], [W, Z, P]]
    assert graph[W][0][0] == graph[P][0][2] == graph[Z][0][2] == N
    near = {v: u for u in (W, P, Z) for v in graph[u][0] if v != N}
    hands = {v: (graph[v][0].index(u) + direction) % 3 for v, u in near.items()}
    assert hands == {int(u): h for u, h in panel["exterior"].items()}
    hands.update({N: 2, W: 0, P: 1, Z: 1})
    lanes = {N: 0, W: 1, P: 1, Z: 1, **dict.fromkeys(near, 0)}
    stock = Counter([N, W, P, Z])
    words = {u: bytearray() for u in graph}
    marks = {u: [0, 0] for u in graph}
    front = [[], []]
    purchased = Counter()
    sent = Counter()

    lane = 0

    def run(u, n, interrupt=False):
        nonlocal lane
        stock[u] += n
        purchased[u] += n
        quiet = 0
        while quiet < 2:
            arrivals = {}
            moved = False
            for x in graph:
                if stock[x] < 2:
                    continue
                assert x in lanes
                if lanes[x] != lane:
                    continue
                for _ in range(min(stock[x] - 1, 3)):
                    moved = True
                    k = hands[x]
                    y = graph[x][0][k]
                    hands[x] = (k + 1) % 3
                    stock[x] -= 1
                    words[x].append(k)
                    sent[x, y] += 1
                    if y != -1:
                        slot = graph[y][1].index(x)
                        assert (y, slot) not in arrivals
                        arrivals[y, slot] = marks[x].copy()
                    else:
                        stock[-1] += 1
            for (y, slot), msg in sorted(arrivals.items()):
                stock[y] += 1
                words[y].append(slot + 3)
                marks[y] = list(map(max, marks[y], msg))
                if y in (N, W):
                    j = int(y == W)
                    front[j].append(marks[y][1 - j])
                    marks[y][j] = len(front[j])
            quiet = 0 if moved else quiet + 1
            lane = 1 - lane
            if interrupt and len(words[N]) == 2:
                assert lane == 1 and stock[W] == 2
                return
        assert all(stock[u] <= 1 for u in graph)

    def verify(label):
        expected = panel["records"][code + "/" + order][label]
        assert expected == dict(
            words={str(u): w.hex() for u, w in words.items() if w},
            n=front[0],
            w=front[1],
            lost=stock[-1],
        )

    for name in order:
        u, bit = (P, code[0]) if name == "P" else (Z, code[1])
        run(u if bit == "1" else graph[u][0][1], 1)
    run(W, 2, launch == "issue")
    verify(launch)
    if launch == "settled" and code in ("10", "01"):
        s = tuple(
            (hands[u] - h) % 3 for u, h in zip((N, W, P, Z), (2, 0, 2, 2), strict=True)
        )
        assert s in CAL["R"]["CUTS"]
        assert CAL["reading"](s) == ((1, 2) if code == "10" else (1, 0))
    start = stock.copy()
    before = sent.copy()
    run(N, size)
    verify(launch + str(size))
    return start, stock, sent - before, purchased


def check():
    data = load()
    assert set(data) == {"-1", "1"}
    for direction, panel in data.items():
        print(direction, evidence(panel))
        for launch in ("settled", "issue"):
            for size in (6, 4):
                starts = []
                ends = []
                counts = []
                grants = {}
                for code in BITS:
                    for order in ("PZ", "ZP"):
                        start, end, flow, g = replay(
                            panel, int(direction), code, order, launch, size
                        )
                        starts.append(start)
                        ends.append(end)
                        counts.append(flow)
                        grants[code] = g
                assert all(t == starts[0] for t in starts)
                if size == 6:
                    assert all(t == ends[0] for t in ends)
                    assert all(t == counts[0] for t in counts)
                    assert sum(counts[0].values()) == 22 + (launch == "issue")
                for u in panel["chart"]:
                    a, b, c, d = (grants[k][int(u)] for k in BITS)
                    assert sorted((a, d)) == sorted((b, c))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
