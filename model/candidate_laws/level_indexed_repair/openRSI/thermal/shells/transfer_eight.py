"""Three delivered comparisons test each transferred clock. See TRANSFER_EIGHT.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIRST = (35, 34, 88, 61, 170, 142)
SECOND = (83, 58, 167, 139, 191, 151)


def records(row):
    _, start, *laps = row
    assert start == [121, 122] and len(laps) == 6
    return tuple(
        [0] + [m - start[1 - side] for _, marks, *_ in laps for m in marks[side]]
        for side in (0, 1)
    )


def slots(six, g):
    # Freeze the published table even on words outside the seven.
    memory = six["SEED"]
    word = [None, None]
    for i in range(2, len(g)):
        special = i % 3 == 1 and memory == six["SPECIAL"]
        slot = 12 if special else 4 * (i % 3) + int(memory[-2:], 2)
        shortcut = i % 3 == 1 and memory[0] + memory[2] + memory[5] == "001"
        word.append((slot, special != shortcut))
        assert g[i] - g[i - 1] in (0, 3)
        memory = memory[1:] + str(int(g[i] > g[i - 1]))
    return word


def whole_keys(w):
    return [None, None] + [
        (i % 3, 3 if w[i] > w[i - 1] else 0) for i in range(2, len(w))
    ]


def stationary(tag, pair, tables, lower, upper, error):
    i, j, k, ell, m, n = pair

    def cost(side, start, end, bound):
        return sum(x[bound] for x in tables[side][start + 1 : end + 1])

    # The multiplier of 19 in 40 units must exceed L but be below U.
    L = cost(1, j, ell, 0) / cost(0, i, k, 1)
    U = cost(1, ell, n, 1) / cost(0, k, m, 0)
    assert L > lower > upper > U > 0
    assert lower * (1 - error) ** 2 > upper * (1 + error) ** 2
    print(
        tag,
        "requires above",
        lower,
        "and below",
        upper,
        "fractional error must exceed",
        error,
    )


def extend(graph, stations, rev, words, a, b, h):
    pred, links, order = graph(stations, rev, words)
    anchors = {}
    for u, v, z, length in [(19, 8, a, 198), (40, 23, b, 153)]:
        for i in range(1, length + 1):
            key = links[v, u][i][u]
            assert key == (u, 2 * i - 1)
            anchors[key] = z[h * length + i]
    latest = {}
    for key in order:
        prior = max((latest[p] for p in pred[key]), default=(a[h * 198] if h else 0))
        if key in anchors:
            assert prior < anchors[key]
            prior = anchors[key]
        latest[key] = prior
    assert max(latest.values()) == a[(h + 1) * 198]


def verify(directory=HERE):
    s = run_path(str(directory / "six_cuts.py"))
    six = run_path(str(directory / "six_bits.py"))
    hold = run_path(str(directory / "whole_hold.py"))
    links = run_path(str(directory / "two_links.py"))
    panels = s["READ"](directory / "six_cuts.json.gz", s["DIGEST"])
    for rev, (key, *rows) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(rows) == 13
        row = rows[7]
        assert row[0] == [520, 381, 96, 6, 3, 34]
        assert s["verify"](row, rev) == (198, 153)
        f, g = records(row)
        assert {a - b for a, b in zip(f[2:], f[1:])} == {0, 2, 3}
        assert f[3] - f[2] == 2 and set(a - b for a, b in zip(f[4:], f[3:])) == {0, 3}
        pred, _, order = links["graph"](s["S"], rev, row[2][0])
        for pair in (FIRST, SECOND):
            i, j, k, ell, m, n = pair
            assert i < k < m <= 198 and j < ell < n <= 153
            assert (g[j], f[k], g[n]) == (i, ell, m)
            for a, b, via in [
                (
                    (19, i),
                    (40, j),
                    (8, 3, 10, 23) if pair == FIRST else (8, 21, 38, 23),
                ),
                ((40, ell), (19, k), (23, 10, 3, 8)),
                ((19, m), (40, n), (8, 21, 38, 23)),
            ]:
                links["path"](
                    pred,
                    order,
                    (a[0], 2 * a[1] - 1),
                    (b[0], 2 * b[1] - 1),
                    (a[0], *via, b[0]),
                )
        seen = {
            slot
            for earlier in rows[:7]
            for slot, _ in slots(six, records(earlier)[1])[2:]
        }
        assert seen == set(range(13))
        word = slots(six, g)
        assert [i for i in range(2, 154) if word[i][1]] == [34]
        a = [None, None] + [(six["LEFT"][i % 3],) * 2 for i in range(2, 199)]
        b = [None, None] + [
            six["enclose"](six["COEFF"][slot]) for slot, _ in word[2:154]
        ]
        stationary(
            "Six earlier advances",
            FIRST,
            (a, b),
            Q(100308, 100000),
            Q(99809, 100000),
            Q(124, 100000),
        )
        tables = []
        for side, w in enumerate((f, g)):
            ends = [hold["prices"](side, x) for x in hold["slopes"]()[side]]
            prices = dict(zip(hold["COLUMNS"], map(sorted, zip(*ends)), strict=True))
            assert min(lo for lo, hi in prices.values()) > 0
            tables.append([None, None] + [prices[k] for k in whole_keys(w)[2:]])
        stationary(
            "Arriving advance",
            SECOND,
            tables,
            Q(147378, 100000),
            Q(96158, 100000),
            Q(1063, 10000),
        )
        # Even without seeing any more of 19 after 167 or the final
        # advance at 40, the last path cannot be afforded.
        assert g[150] == 188
        tables[1][151] = (prices[(1, 0)][0], max(prices[(1, t)][1] for t in (0, 3)))
        cheap = dict(
            zip(hold["COLUMNS"], hold["prices"](0, hold["slopes"]()[0][1]), strict=True)
        )
        for r in range(168, 192):
            # Phase zero decreases with d when there is no advance.
            tables[0][r] = (cheap[r % 3, 0],) * 2
        stationary(
            "Even cheapest future at 19",
            SECOND,
            tables,
            Q(147378, 100000),
            Q(11209, 10000),
            Q(67, 1000),
        )
        for p, q in ((20, 19), (59, 57)):
            A, B = 198 * p + 153 * q, 153 * p + 198 * q
            a = [(p * i + q * (v + 2)) * B for i, v in enumerate(f)]
            b = [(p * i + q * (v + 4)) * A for i, v in enumerate(g)]
            assert all(all(x < y for x, y in zip(z, z[1:])) for z in (a, b))
            assert all(a[i] > b[j] for i, j in enumerate(f) if j > 0)
            assert all(b[j] > a[i] for j, i in enumerate(g) if i > 0)
            assert all(a[198 * h] == b[153 * h] == h * A * B for h in range(1, 7))
            for h, (words, *_) in enumerate(row[2:]):
                extend(links["graph"], s["S"], rev, words, a, b, h)
        print("Reversed", rev, "both controls pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
