"""Resolve two indistinguishable price responses by one locally paid turn."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "wheel.py"))
R = run_path(str(HERE / "verify.py"))
SOURCE = run_path(str(HERE.parent / "read.py"))
EARLY = run_path(str(HERE.parents[2] / "read.py"))
DIGEST = "db15d2ee873b08ef87dbe59f1fcd4929b2dc371bce4ee53d2af42920b5eafdfb"
TRIPLE = bytes(range(3))


def price_strip(bills, stage, buyer):
    end = 32 + 12 * stage
    prices = [
        bills[str(t)]["requests"][buyer].count("1") for t in range(end - 8, end + 1)
    ]
    return tuple(b - a for a, b in zip(prices, prices[1:]))


def identify(wheels, initial, read):
    """The callback receives a single P intake number and a yes/no target."""
    a, b, i, c0, c1 = W["decode"](wheels, initial)
    assert abs(c0 - c1) == 1
    return (a, b) if read(37 + i, c0) else (b, a)


def certify(wheels):
    """Count all two-residue possibilities, without restricting the grants."""
    counts = Counter()
    for phases in product(range(8), repeat=2):
        first = W["prices"](W["window"](wheels, phases, 0)[0])
        second = W["prices"](W["window"](wheels, phases, 1)[0])
        calls = []

        def answer(t, cost):
            calls.append(t)
            return second[t - 37] == cost

        fit, other = identify(wheels, first, answer)
        assert fit == phases and len(calls) == 1
        counts[first] += 1
        for j in range(9):
            actual = W["window"](wheels, fit, j)
            rival = W["window"](wheels, other, j)
            assert (actual[0] == rival[0]) == (j % 2 == 0)
            assert actual[0] == W["window"](wheels, fit, j + 8)[0]
    assert len(counts) == 32 and set(counts.values()) == {2}


def at_p(word, doors, h, s, f, active):
    """P's complete issue and intake groups through 128, including extra issues."""
    groups = word.split(TRIPLE)
    assert not groups.pop(0)
    pairs = []
    prefix = []
    issue = 0
    for t in range(1, 129):
        if active and t in range(33, 118, 12):
            assert groups[issue] == b""
            prefix.append(b"")
            issue += 1
        w = groups[issue]
        issue += 1
        assert all(3 <= c < 6 for c in w) and len(set(w)) == len(w)
        assert 3 + doors.index(h) in w
        pairs.append(tuple(int(3 + doors.index(u) in w) for u in (s, f)))
        prefix.append(w)
    return tuple(pairs), tuple(prefix)


def reports(run, chart, p, h, tag):
    """Each new leaf mark at H, together with its age in H's P receipts."""
    code = 3 + chart[h][1].index(p)
    out, back = run["marks"][tag]
    ops = bytes.fromhex(run["record"]["words"][str(h)])
    counts = [0]
    last = 0
    dates = {}
    for op, m in zip((v for v in ops if v >= 3), back, strict=True):
        q = counts[-1] + (op == code)
        counts.append(q)
        if m > last and q <= 136:
            assert op == code and q not in dates and out[m - 1] < len(counts) - 1
            dates[q] = q - counts[out[m - 1]]
        last = m
    return dates


def audit(lab, reference, stats):
    p, h, d, s, x, f, y = sites = lab["sites"]
    assert sites == reference["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    wheels = (W["wheel"](chart, p, s, x, 1), W["wheel"](chart, p, f, y, 2))
    certify(wheels)

    # D's external doors use the previous free release. No new D prices enter.
    def exterior(w):
        code = 3 + chart[d][1].index(f)
        return tuple(bytes(b for b in g if b != code) for g in w.split(TRIPLE)[1:129])

    old = exterior(bytes.fromhex(reference["runs"]["free"]["words"][str(d)]))
    assert len(old) == 128 and chart[d] == reference["chart"][str(d)]
    book = {}
    prices = {}
    decoded = set()
    prefixes = {}
    for key, run in lab["runs"].items():
        count, prefixes[key], _ = R["replay"](lab, chart, key)
        stats["payments"] += count
        raw = run["record"]["words"]
        assert exterior(bytes.fromhex(raw[str(d)])) == old
        readings, word = at_p(
            bytes.fromhex(raw[str(p)]), chart[p][1], h, s, f, key[2] == "1"
        )
        book[key] = word
        if key[2] == "0":
            continue
        bills = run["bills"]
        initial = price_strip(bills, 0, 0)

        def extra(t, cost):
            def total(j):
                return bills[str(j)]["requests"][0].count("1")

            return total(t) - total(t - 1) == cost

        choice, other = identify(wheels, initial, extra)
        assert choice not in decoded
        decoded.add(choice)

        # The same answer is available to P on the live ordinary intakes.
        # Word indices after the pulse include one empty intake after 32.
        def from_count(t, cost):
            return 3 - len(word[t]) == cost

        assert identify(wheels, tuple(3 - len(g) for g in word[24:32]), from_count) == (
            choice,
            other,
        )
        dates = {tag: reports(run, chart, p, h, tag) for tag in ("X", "Y")}
        zeros = []
        for j in range(9):
            pairs, returned, doors = W["window"](wheels, choice, j)
            unchosen = W["window"](wheels, other, j)
            t = 25 + 12 * j
            assert readings[t - 1 : t + 7] == pairs
            assert sum(a for a, b in pairs) == 3 and sum(b for a, b in pairs) == 6
            prices[key, j] = price_strip(bills, j, 0)
            assert W["prices"](pairs) == prices[key, j]
            assert sum(prices[key, j]) == 7
            zeros.append(prices[key, j].count(0))
            assert zeros[-1] in (2, 3)
            deposits = tuple(int(d in door) for door in doors)
            expected = tuple(
                3 - a - len(g)
                for a, g in zip(deposits, old[t - 1 : t + 7], strict=True)
            )
            assert price_strip(bills, j, 1) == expected
            for i, tag in enumerate(("X", "Y")):
                actual = {q: v for q, v in dates[tag].items() if t + j <= q < t + j + 8}
                pred = {t + j + k: 3 for k, row in enumerate(returned) if row[i]}
                assert actual == pred and len(pred) == 1 + i, (
                    p,
                    key,
                    j,
                    tag,
                    actual,
                    pred,
                )
                if j >= 2:
                    stats[tag] += len(pred)
                    stats["wrong " + tag] += sum(
                        not unchosen[1][q - t - j][i] for q in pred
                    )
            if j >= 2:
                stats["P"] += 8
                stats["D"] += 8
                stats["wrong P"] += sum(
                    a != b for a, b in zip(pairs, unchosen[0], strict=True)
                )
                stats["wrong D"] += sum(
                    a != (d in door)
                    for a, door in zip(deposits, unchosen[2], strict=True)
                )
        assert zeros[0] == zeros[8] == 2
        assert zeros.count(3) == 2
    # No answer from P's unmarked passive book, even with door names.
    assert len(book) == 16 and len(decoded) == 8
    for slow, fast in product("SX", ("FV", "YW")):
        a, b = [v + slow for v in fast]
        assert book[a + "0"] == book[b + "0"]
        for k in (a, b):
            assert book[k + "0"][:32] == book[k + "1"][:32]
        first = next(
            i
            for i, (u, v) in enumerate(
                zip(book[a + "1"], book[b + "1"], strict=True), 1
            )
            if u != v
        )
        stats["first", first - 1] += 1
    for fast, answer in (("FV", "FS"), ("YW", "YX")):
        panels = [(fast[0] + "S1", fast[1] + "X1"), (fast[0] + "X1", fast[1] + "S1")]
        for arm in ((s, x), (f, y)):

            def words(panel):
                return Counter(tuple(prefixes[k][u] for u in arm) for k in panel)

            assert words(panels[0]) == words(panels[1])

            def complete(panel):
                return Counter(
                    tuple(lab["runs"][k]["record"]["words"][str(u)] for u in arm)
                    for k in panel
                )

            stats["late difference"] += complete(panels[0]) != complete(panels[1])
        for j in range(9):

            def observed(panel):
                return Counter(prices[k, j] for k in panel)

            assert (observed(panels[0]) == observed(panels[1])) == (j % 2 == 0)
        assert {
            k[:2] for panel in panels for k in panel if prices[k, 1].count(0) == 3
        } == {answer}
    return prefixes


def compare(lab, prefixes, stats):
    """Change only what happens after the last measurement."""
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    raw, carried = {}, {}
    assert set(lab["runs"]) == set(prefixes)
    for key, run in lab["runs"].items():
        count, before, carried[key] = R["replay"](lab, chart, key, balance=True)
        assert before == prefixes[key]
        stats["balanced"] += count
        raw[key] = run["record"]["words"]
    for fast, mode in product(("FV", "YW"), "01"):
        keys = [v + w + mode for v in fast for w in "SX"]
        for u in chart:
            a, b, c, e = (raw[k][str(u)] for k in keys)
            if u in (s, x):
                assert a == c and b == e
            elif u in (f, y, d):
                assert a == b and c == e
            elif u == p:
                if mode == "0":
                    assert a == c and b == e and a != b
                else:
                    assert len({a, b, c, e}) == 4
            else:
                assert a == b == c == e
        for tag in ("X", "Y"):
            a, b, c, e = (lab["runs"][k]["marks"][tag] for k in keys)
            if tag == "X":
                assert a == c and b == e
            else:
                assert a == b and c == e
        if mode == "0":
            for u, v in zip(keys[:2], keys[2:], strict=True):
                # Reconstructed headers at P are a stronger question than the
                # stored payment word. Adding a Y monitor can answer early.
                pairs = list(zip(carried[u], carried[v], strict=True))
                assert all(a[:2] == b[:2] for a, b in pairs)
                leak = next(i for i, (a, b) in enumerate(pairs, 1) if a[2] != b[2])
                stats["Y header", leak] += 1


def check():
    stats = Counter()
    labs = SOURCE["archive"](HERE / "books.json.gz", DIGEST)
    previous = SOURCE["archive"](HERE.parents[2] / "books.json.gz", EARLY["DIGEST"])
    balanced = SOURCE["archive"](
        HERE / "balanced.json.gz",
        "df49856c201d45d6efd98b282f2d1eac13b16101610dd0b738d1422f51c6838c",
    )
    for lab, reference, later in zip(labs, previous, balanced, strict=True):
        assert lab["sites"] == later["sites"]
        prefixes = audit(lab, reference, stats)
        compare(later, prefixes, stats)
    assert [stats[k] for k in ("X", "Y", "P", "D")] == [112, 224, 896, 896]
    assert [stats["wrong " + k] for k in ("X", "Y", "P", "D")] == [0, 224, 192, 256]
    assert stats["late difference"] == 6
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
