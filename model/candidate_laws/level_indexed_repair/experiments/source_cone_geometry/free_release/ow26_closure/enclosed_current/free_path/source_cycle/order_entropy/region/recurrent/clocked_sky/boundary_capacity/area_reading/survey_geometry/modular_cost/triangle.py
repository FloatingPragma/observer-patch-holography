"""Read the balanced clock price from work measured in one uninterrupted circuit."""

from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "budgets.py"))
W = B["W"]
F = B["F"]
PAIRS = W["PAIRS"]
DOC = HERE / "triangle.json.gz"


def plan():
    panel, move, _, states, _ = B["Q"]["census"]()
    science = F["cycle"](move, states, [7, 7], [1] * 4)
    assert len(science) == 216
    query = [u for u in panel["sites"] for _ in range(18)]
    return science, query


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    warm = bank["F"]["WARM"]
    science, query = plan()
    ordinary = bank["acquire"]([*warm, *science])
    probe = bank["acquire"]([*warm, *(v for u in science for v in [u, *query])])
    return json.dumps([ordinary, probe], sort_keys=True, separators=(",", ":")).encode()


def survey(panel, rows, opening):
    """Only the sender's copies contribute to the four local counters."""
    sites = panel["sites"]
    out = []
    counts = [[0] * 4 for _ in sites]
    for n in range(18):
        for j, u in enumerate(sites):
            path, _, last = rows[18 * j + n]
            assert path[0] == u
            assert n < 17 or last == opening
            for payer in path:
                counts[j][sites.index(payer)] += 1
        out.append(
            tuple(
                counts[i][i] + counts[j][j] - counts[i][j] - counts[j][i]
                for i, j in PAIRS
            )
        )
    assert all(n % 3 == 0 for row in counts for n in row)
    assert out[-1] == (30, 30, 30, 36, 36, 36)
    return tuple(out)


def observed(ordinary, probe):
    panel, moves, _, states, _ = B["Q"]["census"]()
    science, query = plan()
    sites = panel["sites"]
    stride = 1 + len(query)
    words = W["QUERY"]["slices"]
    data = list(words(ordinary))
    measured = list(words(probe))
    warm = len(data) - len(science)
    assert warm == 6 and measured[:warm] == data[:warm]
    assert len(data) == ordinary["collector"] == 222
    assert len(measured) == probe["collector"] == 15774
    assert data[warm:] == measured[warm::stride]
    traces = list(W["G"]["routes"](panel, ordinary))
    runs = list(W["G"]["routes"](panel, probe))
    assert traces[warm:] == runs[warm::stride]
    census = Counter()
    reference = defaultdict(Counter)
    trials = []
    for pos, (path, end, last) in enumerate(traces[warm:]):
        initial = tuple((v + 1) % 3 for v in traces[warm + pos - 1][2])
        assert path[0] == science[pos]
        assert moves[initial][path[0]] == tuple((v + 1) % 3 for v in last)
        census[initial, path[0]] += 1
        start = warm + pos * stride + 1
        lengths = survey(panel, runs[start : start + len(query)], last)
        c = sites.index(end[0])
        for i in range(1, 4):
            if i == c:
                continue
            role = (0, i, c, 6 - i - c)
            indices = [PAIRS.index(tuple(sorted((role[a], role[b])))) for a, b in PAIRS]
            values = tuple(tuple(v[k] for k in indices) for v in lengths)
            cut, outcome = (end, sites[i]), (last[0], last[i])
            reference[cut][outcome] += 1
            trials.append((cut, outcome, values))
    assert len(census) == 4 * len(states) == 216 and set(census.values()) == {1}
    assert len(reference) == 12
    for counts in reference.values():
        assert sorted(counts.values()) == [2, 2, 2, 3, 3, 7, 7, 10]
    return [(cut, v, reference[cut][x]) for cut, x, v in trials]


def price(v):
    """Read the 17-grant triangle first. Only one shape needs a second budget."""
    x, y, _, t, _, _ = v[16]
    if t == 35 or x == y == 29:
        return 10
    if x < y:
        return 7
    if t == 33 or (x, y) == (28, 27):
        return 3
    if (x, y, t) == (29, 28, 34) and v[1][3] > 3:
        return 3
    return 2


def distinguish(trials):
    pairs = list(dict.fromkeys((v, w) for _, v, w in trials))
    assert len(pairs) == 84
    features = [(n, e) for n in range(17) for e in range(6)]
    groups = {}
    wrong = [
        (i, j) for i, j in combinations(range(84), 2) if pairs[i][1] != pairs[j][1]
    ]
    all_pairs = (1 << len(wrong)) - 1
    masks = []
    for n, e in features:
        groups[n, e] = d = Counter()
        for i, (v, _) in enumerate(pairs):
            d[v[n][e]] |= 1 << i
        m = 0
        for i, j in wrong:
            m = (m << 1) | (pairs[i][0][n][e] != pairs[j][0][n][e])
        masks.append(m)
    assert all((a | b | c) != all_pairs for a, b, c in combinations(masks, 3))
    for n in range(18):
        assert any(v[n] == u[n] and a != b for (v, a), (u, b) in combinations(pairs, 2))

    # At a node keep a bit for each example consistent with the answers so far.
    classes = Counter()
    for i, (_, w) in enumerate(pairs):
        classes[w] |= 1 << i
    full = (1 << len(pairs)) - 1

    def depth_ok(edges, depth, budgets=range(17)):
        choices = [tuple(groups[n, e].values()) for n in budgets for e in edges]

        @lru_cache(None)
        def solve(rows, remaining):
            if any(rows & ~group == 0 for group in classes.values()):
                return True
            if not remaining:
                return False
            return any(
                all(solve(rows & cell, remaining - 1) for cell in cells)
                for cells in choices
                if all(rows & ~cell for cell in cells)
            )

        return solve(full, depth)

    assert not depth_ok((0, 1, 3), 3)
    assert not depth_ok(range(6), 2)
    assert depth_ok(range(6), 3, (16, 1))
    print(
        len(wrong),
        "conflicting pairs. Minimum fixed 4, adaptive triangle 4, adaptive all 3.",
    )


def check():
    raw = gzip.decompress(DOC.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "82c3bfb7f8562fc40d455aae164541a4c5d483436168291b7a06ae3725b8412f"
    )
    if sys.argv[1:]:
        assert acquire() == raw
    trials = observed(*json.loads(raw))
    assert len(trials) == 432 and all(price(v) == w for _, v, w in trials)
    repeat = (29, 28, 29, 34, 35, 34)
    assert [(cut, v[16], v[1][3], w) for cut, v, w in trials[:4]] == [
        (((7, d), i), repeat, u, w)
        for d in (0, 1)
        for i, u, w in [(33, 3, 2), (65, 4, 3)]
    ]
    assert Counter((v[1][3], w) for _, v, w in trials if v[16] == repeat) == {
        (3, 2): 6,
        (4, 3): 6,
    }
    assert len({(v[16][0], v[16][1], v[16][3]) for _, v, w in trials}) == 17
    print(
        "432 event prices on 12 clocks and pairs. Identical science books at every purchase."
    )
    distinguish(trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat both circuits.")
    check()
