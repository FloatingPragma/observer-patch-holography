"""Read the balances from archived grants, then test the new purchases."""

from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "geometry.py"))
P, R, W = G["P"], G["R"], G["W"]
N, rank = G["N"], G["rank"]


def archive(path):
    return json.loads(decompress(path.read_bytes()))


def tapes(words):
    return list(map(bytes.fromhex, words))


def observed(row, d, slots):
    initial = tuple(next(v for v in reversed(w) if v < 3) for w in tapes(row["words"]))
    visits = set()
    records = {}
    words = set()
    for ell, j, a, b, primer, first, *_ in archive(P["HERE"] / "four_cycles.gz"):
        if ell != row["level"]:
            continue
        start, _ = P["replay"](
            d, slots, initial, [7] * j + [4] * a + [10] * b, tapes(primer)
        )
        raw = tapes(first)
        end, t = P["replay"](d, slots, start, [1] * N, raw)
        assert end == start and len(set(t)) == N and visits.isdisjoint(t)
        visits.update(t)
        records[min(t)] = ((j, a, b), t)
        # Read every actual payment at observer 0, separately from the 865 cuts.
        w = raw[6]
        assert w.count(d[6].index(7)) == w.count(d[6].index(-1)) == 27
        assert w.count(slots[6][7]) == 9
        assert len(w) == 162
        words.add(min(w[i:] + w[:i] for i in range(0, len(w), 2)))
    print(row["level"], len(words), "cyclic local words at observer 0")
    assert len(words) == 1
    assert visits == G["ORBITS"]["openings"](d) and len(records) == 126
    return list(zip(*(records[v] for v in sorted(records)), strict=True))


def measured(row):
    assert row["sites"][6] == 0
    doors, slots = R["contacts"](row)
    d = [[v if v < 12 else -1 for v in door] for door in doors]
    labels, tours = observed(row, d, slots)
    rows, z, a, b, diff = G["verify"](d, tours)
    # Under saturation one extra reading suffices on the original placements.
    h = [7 * x - 3741 for x in z[2]]
    residuals = [
        [x - k * t for x, t in zip(r, h, strict=True)]
        for k, r in ((2, a), (2, b), (6, diff))
    ]
    assert rank(rows + residuals) == rank(rows) == {2: 16, 202: 15}[row["level"]]
    assert rank(rows + [diff]) == rank(rows + [diff] + z) == 16
    assert all(sum(r) == 0 for r in residuals)
    print("Observed differences", len(set(diff)), min(diff), max(diff))
    assert (len(set(diff)), min(diff), max(diff)) == (35, -42, 48)
    if row["level"] == 202:
        # Even fixing the registered balance leaves real constraints at the centres.
        ids = [labels.index(k) for k in ((13, 1, 2), (12, 1, 2))]
        assert [(a[i], b[i], diff[i]) for i in ids] == [(-3, -8, -17), (3, 8, 14)]
        assert [
            sum(r[i] for r in group for i in ids) for group in (z[3:6], z[10:13])
        ] == [1684, 1694]
        assert 0 not in diff
        assert any(14 * r[ids[0]] + 17 * r[ids[1]] for r in rows[1:])
        assert any(sum(r[i] for i in ids) for r in rows[1:])
        for (_, delta, _, _, counts), expected in zip(W["ENDS"], (3, -4), strict=True):

            def mix(v):
                return W["mix"](v, counts)

            assert all(mix(r) == 0 for r in rows[1:])
            assert mix(diff) == expected
            values = list(map(mix, z))
            assert (
                sum(values[3:6]) - sum(values[10:13])
                == delta
                == F(27 - 2 * expected, 21)
            )
            assert all(G["defect"](values[i : i + 7]) for i in (0, 7))
            print(
                "Endpoint difference",
                expected,
                "pair gap",
                delta,
                "both Gram tests fail",
            )
    return [F(sum(r), len(r)) for r in z]


def predict(counts):
    # Use only the contact readings and passive branches. No survey words here.
    grids = {c: G["gram"](counts[i : i + 7]) for c, i in ((0, 0), (3, 7))}
    arms = {}
    for c, g in grids.items():
        for i, v in enumerate(R["CENTRES"][c]):
            j, k = (i + 1) % 3, (i + 2) % 3
            arms[v] = g[i][i] - g[i][j] * g[i][k] / g[j][k]
    arms[9] = 3 - 1 / arms[8]
    for v in (4, 5, 7, 10, 11):
        arms[v] = F(1, 3)
    assert arms[0] == 1 / (3 - arms[1] - arms[2])
    m = [[F(0)] * 12 for _ in range(12)]
    m[0][0] = 1 / (3 - arms[1] - arms[2] - arms[3])
    for i, p in enumerate(G["ORBITS"]["PARENTS"], 1):
        for j in range(i):
            m[i][j] = m[j][i] = arms[i] * m[p][j]
        m[i][i] = arms[i] + arms[i] ** 2 * m[p][p]
    for i, ds in enumerate(G["orders"]((0, 0, 0, 0))):
        for j in range(12):
            assert 3 * m[i][j] - sum(m[u][j] for u in ds if u >= 0) == int(i == j)
    for c, peers in R["CENTRES"].items():
        assert grids[c] == [
            [m[i][j] - m[i][c] - m[c][j] + m[c][c] for j in peers] for i in peers
        ]
    return m


def survey(row, trial, m):
    assert row["sites"] == trial["sites"] and len(trial["purchases"]) == 13
    chart = R["contacts"](row)
    settle = R["settle"]
    base, lane, _, _ = settle(
        row, chart, [1] * 12, trial["first"], 0, tapes(trial["primer"])
    )
    for col, words in enumerate(trial["purchases"]):
        logs = tapes(words)
        budget = [0] * 12
        budget[col if col < 12 else 7] = 108990 if col < 12 else 108989
        end = settle(row, chart, budget, base, lane, logs)[0]
        if col == 12:
            assert end != base
            continue
        assert end == base
        for i, word in enumerate(logs):
            assert word.count(0) == word.count(1) == word.count(2) == 108990 * m[i][col]


def check():
    G["check"]()
    rows = {
        (r["level"], r["priority"]): r
        for r in archive(HERE.parent / "books.json.gz")
        if r["kind"] == "work"
    }
    estimates = {n: predict(measured(rows[n, False])) for n in (2, 202)}
    assert estimates[2] == estimates[202]
    seen = set()
    for trial in archive(HERE / "survey.json.gz"):
        key = trial["level"], trial["priority"]
        assert key not in seen
        seen.add(key)
        survey(rows[key], trial, estimates[key[0]])
    assert seen == set(rows) == {(n, p) for n in (2, 202) for p in (False, True)}
    print("576 matching turn counts and four failed restorations one unit short")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
