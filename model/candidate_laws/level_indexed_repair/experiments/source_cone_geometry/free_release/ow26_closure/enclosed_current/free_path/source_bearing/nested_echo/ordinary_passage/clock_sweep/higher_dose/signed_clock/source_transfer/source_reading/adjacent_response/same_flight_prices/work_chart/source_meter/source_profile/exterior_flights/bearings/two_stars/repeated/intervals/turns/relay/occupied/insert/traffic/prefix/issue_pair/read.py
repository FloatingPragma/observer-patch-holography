"""Can 52 space consecutive issues evenly? Can 16 date its issues as they occur?"""

from collections import Counter, defaultdict
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "fourth_clock.py"))
R, C = F["R"], F["C"]
DIGEST = "4e3be61f8209e7d207fb5e533814b64dcb30898bbbda9cdac61609abb495afcf"


def contacts(words, roster, observer):
    """Match this observer's actual issues to local receipts by door and ordinal."""
    received = defaultdict(list)
    for v in roster[str(observer)][0]:
        code = 3 + roster[str(v)][1].index(observer)
        received[v] = [
            (v, i) for i, c in enumerate(bytes.fromhex(words[str(v)])) if c == code
        ]
    sent = Counter()
    for i, c in enumerate(bytes.fromhex(words[str(observer)])):
        if c >= 3:
            continue
        v = roster[str(observer)][0][c]
        target = received[v][sent[v]]
        sent[v] += 1
        yield i, c, target
    assert all(sent[v] == len(d) for v, d in received.items())


def stamps(words, early):
    # Unit 1/3072. The earlier dates used 1/1024 and subtracted 3 of the
    # present units at 35. Subtract 2 there instead, retaining all other marks.
    return {(v, i): 3 * t + int(v == 35) for (v, i), t in F["phase"](words, early)}


def local_gap(row, roster, early, j, x, prior, entries):
    words = row["words"]
    stop = row["after"]["16"]
    assert len(entries) == 1 + prior + stop + 2
    assert [entry["version"] for entry in entries] == list(range(len(entries)))
    prefix = bytes.fromhex(words["16"])[: stop + 2]
    current = entries[prior + 1 :]
    n = 0
    for op, entry in zip(prefix, current, strict=True):
        if op < 3:
            assert entry["kind"] == "debit" and entry["contact"][1] == op
        else:
            assert entry["kind"] == "credit"
            assert entry["latestForeignCredit"] == row["front"]["16"][n]
            n += 1
    assert prefix[-3:] == bytes((5, 1, 2))
    assert current[-3]["latestForeignCredit"] == {8: 73, 14: 88, 60: 207}[j]
    assert [v["contact"][1:] for v in current[-2:]] == [[1, j + 29], [2, j + 30]]
    paid = bytes.fromhex(words["33"])[row["before"]["33"] : row["after"]["33"]]
    assert paid[:2] == bytes((3, 4 if x else 5)) and paid[2] < 3
    dates = stamps(words, early)
    a, b = [v for i, _, v in contacts(words, roster, 16) if i in (stop, stop + 1)]
    assert a[0] == 33 and b[0] == 7
    return dates[a], dates[b]


def prefixes(replies, roster):
    journals = R["load"](HERE / "prefixes.json.gz", DIGEST)
    assert journals.keys() == replies.keys() and len(replies) == 2
    comparisons = 0
    for name, raw in journals.items():
        panel = replies[name]
        for e, j in product((0, 1), (8, 14, 60)):
            pairs = []
            for x in (0, 1):
                y = 0 if x else 1 + int(j == 60)
                key = f"{e}/{j}/{x}/{y}"
                entries = raw["trials"][key]
                if x == 0:
                    reference = entries
                assert entries == reference
                pairs.append(
                    local_gap(
                        panel["arms"][key],
                        roster,
                        e,
                        j,
                        x,
                        raw["prior"],
                        entries,
                    )
                )
            (a, b), (c, d) = pairs
            assert (c - a, d - b) == (6, 0)
            assert a - b == 3 * {8: 1552, 14: 1562, 60: 1642}[j]
            comparisons += 1
    return comparisons


def runs(words, roster, dates):
    w = bytes.fromhex(words["52"])
    targets = {i: t for i, _, t in contacts(words, roster, 52)}
    for yes, g in groupby(enumerate(w), lambda item: item[1] < 3):
        if not yes:
            continue
        group = list(g)
        letters = "".join(str(c) for _, c in group)
        bydoor = {c: targets[i] for i, c in group}
        if all(c in bydoor and bydoor[c] in dates for c in (1, 2)):
            assert bydoor[1][0] == 35 and bydoor[2][0] == 33
            diff = dates[bydoor[1]] - dates[bydoor[2]]
            assert diff == 2 * (letters.index("1") - letters.index("2"))
            yield letters


def contract(row, roster, e, marks):
    """Collapse each consecutive issue run at 52 with known relative offsets."""
    edges, _, targets = C["graph"](row, roster, e, fixed=marks, scale=1536)
    # Find graph indices using the same first appearance of a directed payment.
    keys = {}
    revised = {}
    base_dates = dict(F["phase"](row["words"], e, 0))
    for s, w in row["words"].items():
        count = [0] * 6
        u = int(s)
        for i, code in enumerate(bytes.fromhex(w)):
            issue = int(code < 3)
            v = roster[s][1 - issue][code % 3]
            t = (u, v) if issue else (v, u)
            count[code] += 1
            node = keys.setdefault((*t, count[code]), len(keys))
            if (u, i) in marks:
                assert targets[node] == marks[u, i] and not issue
                revised[node] = marks[u, i] if v == 52 else 3 * base_dates[u, i]
    assert len(keys) == len(edges)
    assert revised.keys() == targets.keys()
    parent = list(range(len(edges)))
    offsets = [0] * len(edges)
    seen = [0] * 3
    gaps = 0
    for yes, g in groupby(bytes.fromhex(row["words"]["52"]), lambda c: c < 3):
        if not yes:
            continue
        for j, c in enumerate(g):
            seen[c] += 1
            x = keys[52, roster["52"][0][c], seen[c]]
            if j == 0:
                first = x
            else:
                gaps += 1
            parent[x] = first
            offsets[x] = 2 * j
    contracted = [[] for x in edges]
    deg = [0] * len(edges)
    for x, links in enumerate(edges):
        for y, base, a in links:
            u, v = parent[x], parent[y]
            new = base + offsets[x] - offsets[y]
            if u == v:
                assert new < 0 and a == 0
            else:
                contracted[u].append((v, new, a))
                deg[v] += 1
    order = [k for k, v in enumerate(deg) if v == 0]
    for u in order:
        for v, _, _ in contracted[u]:
            deg[v] -= 1
            if not deg[v]:
                order.append(v)
    assert len(order) == len(edges)
    fixed = {}
    for x, t in targets.items():
        assert fixed.setdefault(parent[x], t - offsets[x]) == t - offsets[x]
    assert C["solve"]((contracted, order, fixed), 1792 * 3, 2304 * 3, True)
    # Which contact receives the small correction matters. Use only dates on
    # the 52 contacts in the second test, and fix dispatches at 16 as well.
    w = bytes.fromhex(row["words"]["16"])
    assert roster["16"][0] == [29, 33, 7]
    tau = 2
    excess = 3 * 1536 + tau
    for j in range(72):
        start = 6 * (j + 1) + e
        assert w[start - 1 : start + 3] == bytes((5, 1, 2, 0))
        assert marks[16, start - 1] == 24 * j * 1536
        for c, delta in ((1, -tau), (2, 0), (0, tau)):
            ordinal = w[: start + 3].count(c)
            x = keys[16, roster["16"][0][c], ordinal]
            send = (24 * j + 4) * 1536 + delta
            arrival = send + 4 * 1536 + int(c == 1) * excess
            if c == 0:
                assert x not in revised
                revised[x] = arrival
            else:
                assert revised[x] == arrival
    precise = {}
    for x, t in revised.items():
        assert precise.setdefault(parent[x], t - offsets[x]) == t - offsets[x]
    assert C["solve"]((contracted, order, precise), excess, excess, True)
    return gaps


def check():
    p, q = R["load"](HERE.parent.parent / "books.json.gz", R["T"]["DIGEST"]).values()
    roster = p["roster"]
    assert roster == q["roster"] and roster["52"][0] == [79, 35, 33]
    rows = []
    for e in (0, 1):
        label = "early-full" if e else "late-full"
        assert p["arms"][label]["words"] == q["arms"][label]["words"]
        rows.append((e, p["arms"][label]))
    replies = R["load"](HERE.parent / "replies.json.gz", R["DIGEST"])
    comparisons = prefixes(replies, roster)
    for batch in (
        replies,
        R["load"](HERE.parent / "middle.json.gz", R["MIDDLE"]),
        F["capture"](),
    ):
        a, b = batch.values()
        assert a == b
        rows.extend((int(k[0]), row) for k, row in a.get("arms", a).items())
    counts = Counter()
    gaps = 0
    for e, row in rows:
        marks = stamps(row["words"], e)
        counts.update(runs(row["words"], roster, marks))
        gaps += contract(row, roster, e, marks)
    assert counts == {"120": 942, "201": 894, "012": 536, "12": 488}
    assert (len(rows), gaps, comparisons) == (54, 17018, 12)
    return counts, gaps, comparisons


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
