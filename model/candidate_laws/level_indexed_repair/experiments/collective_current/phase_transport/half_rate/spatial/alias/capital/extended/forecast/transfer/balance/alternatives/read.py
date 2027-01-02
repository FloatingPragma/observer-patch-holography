"""Two retrospective one-grant comparisons on the first and last recorded cuts."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "ten/read.py"))
B, L = D["B"], D["L"]
A, Q = B["A"], B["Q"]
SHORT = "9a0566a9d4efc160b063cbdd28ec43f65cbeb40d64c1e9c80ea0e46e3eea9ebf"
FIXED = ("-bb", "fff", "-bf", "ffb")
SHIFT = ("-bb", "ooo", "-bo", "oob")
PHASE = ("off", "foo", "ffo", "oof")


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return iter(json.loads(raw))


def jobs(readers, rings, chart, start, books, stops, orders):
    """Recheck the two work measurements, made on different copies."""
    arms = L["A"]["LAB"]["appointments"](readers, rings)
    order = D["A"]["order"](rings)
    totals = []
    for k, ((sizes, offers), short) in enumerate(
        zip(stops[:2], orders, strict=True), 1
    ):
        prefix = B["T"]["CHECK"](chart, books, sizes, readers[1], k)
        states = {x: B["at_cut"](prefix[x], start[x]) for x in order}
        price = D["SHORT"]["bill"](chart, prefix, states, order, short)
        long = []
        for arm, reader, (full, _) in zip(arms, readers[:2], offers, strict=True):
            x = L["PAID"]["companion"](chart, prefix, books, reader, k)
            y = B["at_cut"](prefix[arm[1]], start[arm[1]])[0] - 1
            local = L["PAID"]["recover"](chart, prefix, start, arm, x, y)
            long.append(sum(L["PAID"]["review"](chart, prefix, arm, local, 20, full)))
        totals.append((tuple(long), price))
    return tuple(totals)


def check_probe(chart, x, prefix, page, d):
    # Use only x's own groups. Require an actual following outgoing group,
    # then another intake confirming the outgoing group is complete.
    groups = list(L["bursts"](page, chart, x))
    prior = sum(inc for inc, _ in L["bursts"](prefix, chart, x))
    assert (prefix[-1] % 8 >= 3) != groups[0][0]
    i = 2 * (d - 1) + int(not groups[0][0])
    (a, payers), (b, issues), (c, _) = groups[i : i + 3]
    assert a and not b and c and len(payers) == len(issues)
    assert all(v in chart for v in payers + issues)
    return prior, frozenset(payers), len(issues)


def panels():
    accounts = archive(A["FILE"], B["DIGEST"])
    short = archive(D["A"]["FILE"], SHORT)
    free = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    tables = defaultdict(dict)
    for n, scan, key, initial, stops in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        roles = A["roles"](readers, rings, chart)
        clients = tuple(v for _, u, w in roles for v in (u, w))
        assert (
            readers[1][0],
            readers[2][0],
            roles[1][0],
            rings[1][-3],
            rings[1][2],
        ) == {
            202: (65180, 64128, 65158, 65163, 65176),
            5: (2034, 2018, 2046, 1993, 2036),
        }[
            n
        ]
        raw = free[f"{n}/{scan}"][key]
        books, _ = Q["validate_release"](chart, rings, key, raw)
        start = dict(zip(sorted(chart), initial, strict=True))
        assert len(chart) == 52
        # Preserve every field of every launch ticket touching this station.
        opening = {
            x: (tuple(tuple(r) for r in raw[0] if x in r[:2]), tuple(start[x]))
            for x in chart
        }
        *tag, orders = next(short)
        assert tag == [n, scan, key]
        costs = jobs(readers, rings, chart, start, books, stops, orders)
        for k in (1, len(stops)):
            *tag, copies = next(accounts)
            assert tag == [n, scan, key, k]
            prefix = B["T"]["CHECK"](chart, books, stops[k - 1][0], readers[1], k)
            current = {x: B["at_cut"](prefix[x], start[x]) for x in clients}
            z = L["PAID"]["companion"](chart, prefix, books, readers[1], k)
            panel = dict(
                costs=costs,
                tickets=len(raw[0]),
                whole={x: (opening[x], books[x]) for x in chart},
            )
            for j, (history, purchase) in enumerate(copies):
                assert len(history) == 20
                frames = [B["frame"](chart, r) for r in history]
                paid, _ = B["pay"](chart, clients, current, frames[:4], purchase)
                more = {x: b"".join(f[x] for f in frames) for x in chart}
                sealed = {x: (opening[x], prefix[x] + more[x]) for x in chart}
                if j == 0:
                    assert all(books[x].startswith(sealed[x][1]) for x in chart)
                words = tuple(
                    tuple(B["marks"](more[r[0]], chart, r)) for r in readers[1:]
                )
                assert all(len(w) == 10 for w in words)
                panel[j] = dict(
                    pages=sealed,
                    words=words,
                    bill=tuple(paid[x] for x in clients),
                    transcript=json.dumps(purchase, sort_keys=True),
                    calls=len(purchase[0]),
                )
                # Record each detector on its own book, without preparation labels.
                v = rings[1][-3]
                a, p, work = check_probe(chart, v, prefix[v], more[v], 4)
                assert not opening[v][0] and a == 2 * k - 1
                panel[j]["fourth"] = work
                if j == 2:
                    left, right = (w[0] for w in panel[0]["words"])
                    expected = set()
                    if z or not (left and right):
                        expected.add(roles[0][0])
                    if left or right:
                        expected.add(rings[1][-4])
                    assert p == expected and work == len(expected)
                if set(key[1:]) <= set("fo"):
                    v = rings[1][2]
                    a, p, work = check_probe(chart, v, prefix[v], more[v], 1)
                    assert a == (1 if k == 1 else 3 * k // 2 - 1 + len(opening[v][0]))
                    panel[j]["first"] = work
                    if j == 2:
                        assert work == 2 - (left ^ right)
            assert len(copies) == 4 and A["FOUR"] == ((0, 0), (1, 0), (0, 1), (1, 1))
            tables[n, scan, k][key] = panel
    assert (
        next(accounts, None) is None and next(short, None) is None and len(tables) == 8
    )
    return tables, layouts


def compare(panel, layout, k, keys):
    _, readers, rings, chart, _ = layout
    us = tuple(r[0] for r in readers[1:])
    clients = tuple(v for _, u, w in A["roles"](readers, rings, chart) for v in (u, w))

    def values(f):
        return tuple(f(panel[t]) for t in keys)

    def same(f):
        results = values(f)
        return Counter(results[:2]) == Counter(results[2:])

    def divided(f):
        results = values(f)
        return set(results[:2]).isdisjoint(results[2:])

    def paid_books(row):
        return (
            tuple(row[2]["pages"][v] for v in clients),
            row[2]["transcript"],
            row["costs"],
        )

    for x in chart:
        assert same(lambda row: row[0]["pages"][x])
    for x in us:
        assert same(lambda row: row["whole"][x])
    assert divided(lambda row: tuple(row["whole"][x] for x in us))
    assert same(lambda row: row["tickets"])
    expected = (67, 9) if keys == PHASE else (66, 8)
    for costs in values(lambda row: row["costs"]):
        assert (sum(sum(t) for t, w in costs), sum(w for t, w in costs)) == expected
    assert divided(lambda row: row[0]["transcript"])
    assert divided(lambda row: row[0]["calls"])
    if keys == PHASE:
        assert values(lambda row: row["tickets"]) == (6,) * 4
        assert sorted(values(lambda row: sum(row[0]["bill"]))[:2]) == [6, 8]
        assert values(lambda row: sum(row[0]["bill"]))[2:] == (7, 7)
        assert divided(lambda row: sum(row[0]["bill"]))
        for arm in (0, 1):
            assert same(lambda row: row[0]["bill"][arm * 2 : arm * 2 + 2])
        for ix, t in enumerate(keys):
            a, b = panel[t][0]["words"]
            assert a in ((0, 1, 1, 0) * 2 + (0, 1), (1, 0, 0, 1) * 2 + (1, 0))
            assert b == (a if ix < 2 else tuple(1 - x for x in a))
        assert values(lambda row: row[2]["first"]) == (2, 2, 1, 1)
        for j in (0, 1):
            assert same(lambda row: row[j]["first"])
        assert divided(lambda row: row[3]["first"])
        return

    if keys == FIXED:
        assert any(not same(lambda row: row["whole"][x]) for x in chart)
    if k > 1 and keys == FIXED:
        assert values(lambda row: row[2]["fourth"]) == (1, 2, 1, 2)
        assert divided(lambda row: sum(row[0]["bill"]))
        return
    a, b = tuple(map(int, "1010101010")), tuple(map(int, "0110011001"))
    assert values(lambda row: row[0]["words"]) == ((a, a), (b, b), (a, b), (b, a))
    assert values(lambda row: row["tickets"]) == (8, 6, 6, 8)
    assert values(lambda row: row[0]["calls"]) == (32, 34, 33, 33)
    assert values(lambda row: row[2]["calls"]) == (30, 31, 30, 31)
    for j, g in enumerate(A["FOUR"]):
        assert values(lambda row: row[j]["bill"]) == ((2, 2 - g[0], 2, 2 - g[1]),) * 4
        if j:
            assert same(lambda row: row[j]["transcript"])
        assert (
            values(lambda row: row[j]["fourth"])
            == ((2, 1, 2, 1), (1,) * 4, (1, 1, 2, 2), (1,) * 4)[j]
        )
    assert same(paid_books) if k == 1 else divided(paid_books)
    assert divided(lambda row: (row["tickets"], row[2]["calls"]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tables, layouts = panels()
    for (level, scan, k), panel in tables.items():
        assert len(panel) == 64
        for keys in (FIXED, PHASE) if k == 1 else (FIXED, PHASE, SHIFT):
            compare(panel, layouts[level], k, keys)
        print(
            level,
            scan,
            k,
            "fourth group and next output",
            "".join(str(panel[t][2]["fourth"]) for t in FIXED),
            "phase group and output",
            "".join(str(panel[t][2]["first"]) for t in PHASE),
        )
    print(
        "Checked 512 cuts, 2048 copies, 128 first/opposite comparisons with only the right grant."
    )
