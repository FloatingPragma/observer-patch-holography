"""Predict fresh D purchases and Y reports from a P price record and one H bit."""

from pathlib import Path
from runpy import run_path
from collections import Counter

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
TRIPLE = R["TRIPLE"]


def predict(chart, sites, options, prices, hbook):
    """No preparation key, D contact, Y report or later run enters."""
    p, h, d, s, x, f, y = sites
    # Only P's prices at 28 through 36. Keep its check at 52 outside the decoder.
    amounts = [R["price"](prices, t) for t in range(28, 37)]
    b = tuple(q - t for q, t in zip(amounts[1:], amounts))
    a, c = options[b]
    u, v = [R["forecast"](chart, sites, arms, 0) for arms in (a, c)]
    i = next(i for i in range(60) if u[i] != v[i])
    assert i + 29 <= 82
    payer = 3 + chart[h][1].index(p)
    bit = int(payer in hbook.split(TRIPLE)[28 + i])
    selected, other = (a, c) if bit == u[i] else (c, a)

    def answer(state):
        due = []
        fast = []
        slow = []
        left, right = state
        for t in range(29, 85):
            _, door, ready = right
            reply = ready and chart[y][0][door] == f
            right, pay = R["step"](chart, f, y, right, 2)
            left, low = R["step"](chart, s, x, left, 1)
            if reply:
                assert p in pay
                due.append(t + 1)
            fast.append(int(d in pay))
            slow.append(int(p in low))
        assert sum(slow[:8]) == 3 and slow[8:] == slow[:-8]
        assert sum(fast[:4]) == 3 and fast[4:] == fast[:-4]
        # Extend through the full 92-contact window for marked returns.
        q = next(t for t in due if t >= 61)
        assert due == list(range(due[0], 86, 4))
        return tuple(range(q, 93, 4)), tuple(fast[32:]), tuple(slow[32:])

    return i + 29, answer(selected), answer(other)


def reports(chart, sites, run):
    p, h, d, s, x, f, y = sites
    code = 3 + chart[h][1].index(p)
    word = bytes.fromhex(run["words"][str(h)])
    outward, learned = run["marks"]
    counts = [0]
    last = 0
    found = []
    for i, (op, m) in enumerate(
        zip((b for b in word if b >= 3), learned, strict=True), 1
    ):
        q = counts[-1] + int(op == code)
        counts.append(q)
        if m > last and 60 < q <= 92:
            assert op == code and outward[m - 1] < i
            assert q - counts[outward[m - 1]] == 3
            found.append(q)
        last = m
    return tuple(found)


def check():
    out = []
    for j, (prior, extra, lab) in enumerate(
        zip(R["archive"](), R["archive"]("second"), R["archive"]("later"), strict=True)
    ):
        p, h, d, s, x, f, y = sites = lab["sites"]
        assert sites == prior["sites"] == extra["sites"]
        chart = {int(k): v for k, v in prior["chart"].items()}
        replay_chart = {int(k): v for k, v in lab["chart"].items()}
        assert all(chart[u] == replay_chart[u] for u in sites)
        options = R["invert"](chart, sites)
        old = prior["runs"] | extra["runs"]
        records = {}
        words_by_origin = Counter()
        total = 0
        residues = {"F": (1, 2), "V": (2, 0), "Y": (3, 0), "W": (0, 2)}
        words = {
            "F": ("0111", "1101"),
            "V": ("1110", "1011"),
            "Y": ("1101", "0111"),
            "W": ("1011", "1110"),
        }
        for key, run in lab["runs"].items():
            pair = key[:2]
            assert key == pair + "56"
            t, (qs, fast, slow), (wrong, rival, _) = predict(
                chart,
                sites,
                options,
                old[pair + "21"]["bills"],
                bytes.fromhex(old[pair + "0"]["words"][str(h)]),
            )
            assert qs[0] % 4 == residues[pair[0]][j]
            assert "".join(map(str, fast[:4])) == words[pair[0]][j]
            total += R["replay"](lab, replay_chart, key, {})
            assert R["inputs"](run, p) == R["inputs"](old[pair + "0"], p)
            assert (
                len(qs) == 8
                and reports(chart, sites, run) == qs
                and not set(qs) & set(wrong)
            )
            paid = bytes.fromhex(run["words"][str(p)]).split(TRIPLE)
            # A check across copies. The earlier buyer never saw these contacts.
            bills = old[pair + "21"]["bills"]
            b = tuple(
                R["price"](bills, t) - R["price"](bills, t - 1) for t in range(29, 37)
            )
            later = tuple(3 - len(g) for g in paid[61:85])
            assert later == 3 * b
            assert R["HARMONIC"]["correlation"](b, later) == (9, 5, 5, 7, 6, 7, 5, 5, 9)
            words_by_origin.update(later[i : i + 8] for i in range(8))
            assert (
                tuple(int(3 + chart[p][1].index(s) in g) for g in paid[61:85]) == slow
            )
            # D counts other suppliers only for its separate absolute check.
            groups = bytes.fromhex(run["words"][str(d)]).split(TRIPLE)[61:85]
            code = 3 + chart[d][1].index(f)
            assert len(groups) == 24 and all(set(g) <= set((3, 4, 5)) for g in groups)
            outside = tuple(tuple(i for i in g if i != code) for g in groups)
            assert tuple(int(code in g) for g in groups) == fast

            def price(t):
                return R["price"](run["bills"], t)

            changes = tuple(price(t) - price(t - 1) for t in range(61, 69))
            assert (
                72 - (price(84) - price(60)) - sum(map(len, outside)) == sum(fast) == 18
            )
            assert fast != rival
            records[pair] = (changes, fast, outside, t)
        assert len(records) == 8
        assert sum(words_by_origin.values()) == 64
        assert all(words_by_origin[w[::-1]] == n for w, n in words_by_origin.items())
        for first, second in ("FV", "YW"):
            for ch in "SX":
                a, b, e, t = records[first + ch]
                c, d1, g, t2 = records[second + ch]
                assert e == g and t == t2
                # The differential forecast uses no external receipt count.
                actual = tuple(i - k for i, k in zip(a, c, strict=True))
                expected = tuple(k - i for i, k in zip(b[:8], d1[:8], strict=True))
                assert actual == expected
                assert sorted(actual) == [-1, -1, 0, 0, 0, 0, 1, 1]
        out.append((total, tuple(records[k][-1] for k in R["ORDERS"])))
    return tuple(out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
