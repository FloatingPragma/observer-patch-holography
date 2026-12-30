"""Read paid shutter, first payload and mechanical dates from bilateral books."""

from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
U, CLOCK = 63159, 63156


def book(row, u=U):
    b = row["books"]
    return bytes.fromhex(b[str(u) if str(u) in b else u]["book"])


def plain(row, u=U):
    return bytes(w % 8 for w in book(row, u))


def first(row):
    return next(j for j, w in enumerate(book(row), 1) if w % 8 >= 3 and w // 8 & 24)


def score(base, row):
    return plain(base) == plain(row), first(row) - first(base)


def best(base, rows):
    eligible = [row for row in rows if row["event"] and row["event"]["qualified"]]
    if eligible:
        return max(eligible, key=lambda r: score(base, r))["gate"]


def archive(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def ordinal(words, debit, number):
    return next(
        j
        for n, j in enumerate(
            (j for j, w in enumerate(words, 1) if (w % 8 < 3) == debit), 1
        )
        if n == number
    )


def ticket(row, t):
    u, v, outgoing, incoming, debit, credit = t
    u, v = int(u), int(v)
    hu, hv = book(row, u), book(row, v)
    i, j = ordinal(hu, True, debit), ordinal(hv, False, credit)
    assert (hu[i - 1], hv[j - 1]) == (outgoing, incoming)
    assert outgoing % 8 < 3 <= incoming % 8 < 6 and outgoing // 8 == incoming // 8
    assert row["books"][str(u)]["doors"][outgoing % 8] == v
    assert row["books"][str(v)]["inlets"][incoming % 8 - 3] == u
    assert sum(x % 8 == outgoing % 8 for x in hu[:i]) == sum(
        x % 8 == incoming % 8 for x in hv[:j]
    )
    return i, j


def bilateral(row):
    for v in row["books"][str(U)]["inlets"]:
        u = U
        for a, b in ((u, v), (v, u)):
            i = row["books"][str(a)]["doors"].index(b)
            j = 3 + row["books"][str(b)]["inlets"].index(a)
            issues = [w // 8 for w in book(row, a) if w % 8 == i]
            receipts = [w // 8 for w in book(row, b) if w % 8 == j]
            assert issues == receipts


def certificate(row, mode):
    u, n, v = row["gate"]
    e = row["event"]
    if not e:
        return
    a, b = e["before"]
    p, q = book(row, u), book(row, v)
    d = sum(w % 8 < 3 for w in p[:a])
    assert e["count"] == min(3, max(0, e["stock"] - 1))
    slot = (e["hand"] + n - d - 1) % 3
    assert slot == e["slot"] and d < n <= d + e["count"]
    good = (
        n == d + e["count"] == d + e["stock"] - 1
        and row["books"][str(u)]["doors"][slot] == v
    )
    assert e["qualified"] == good
    if not good:
        return
    op, oq = map(bytes.fromhex, e["open"])
    gp, gq = map(bytes.fromhex, e["gated"])
    aa, bb = e["next_cut"]
    assert (p[a:aa], q[b:bb]) == (gp, gq)
    assert len(op) == e["count"] and op[-1] % 8 == slot
    needed = 3 + row["books"][str(v)]["inlets"].index(u)
    (deposit,) = [w for w in oq if w % 8 == needed]
    assert deposit // 8 == op[-1] // 8
    if mode == "restore":
        assert (op, oq) == (gp, gq) and "paid" not in e
    else:
        assert gp == op[:-1] and gq == bytes(w for w in oq if w % 8 != needed)
        bp, bq = e["reopen_cut"]
        assert (p[aa:bp], q[bb:bq]) == tuple(map(bytes.fromhex, e["intervening"]))
        assert all(w % 8 >= 3 for w in p[aa:bp]) and all(w % 8 < 3 for w in q[bb:bq])
        assert e["paid"][:2] == [str(u), str(v)] and e["paid"][4] == n
        assert ticket(row, e["paid"]) == (bp + 1, bq + 1)
        assert (p[bp] % 8, q[bq] % 8) == (slot, needed)


def difference(a, b):
    assert len(a) == len(b)
    return next((j for j, (x, y) in enumerate(zip(a, b), 1) if x != y), None)


def wave(row):
    p = plain(row)
    clk = 3 + row["books"][str(U)]["inlets"].index(CLOCK)
    groups, intake = [], []
    for j, x in enumerate(p, 1):
        if x >= 3:
            intake.append(x)
        else:
            if clk in intake:
                assert len(set(intake)) == len(intake)
                groups.append((j, len(intake) - 2))
            intake = []
    return groups


def verify(key, row, base, mode, bit, late):
    d = int(key[-1])
    assert row["prep"] == base["prep"]
    for t in row["prep"]:
        ticket(row, t)
    assert row["source"][0] == base["source"][2]
    if bit:
        assert (
            row["source"][1]
            == base["stages"]["choice"]
            == [3 * (d + late), base["source"][3] + 2]
        )
    else:
        assert row["source"][1] is None
    for u in row["books"].keys() & base["books"].keys():
        assert all(
            row["books"][u][s] == base["books"][u][s] for s in ("doors", "inlets")
        )
        if mode == "restore":
            assert book(row, u) == book(base, u)
    certificate(row, mode)
    bilateral(row)


def panel(key, which, late, group, orig):
    d = int(key[-1])
    for mode in ("restore", "delay"):
        matched = group[f"{mode}/both/8"], group[f"{mode}/both/16"]
        labeldate = (29 if late == 0 else 35) + 6 * d
        if which == late == 1 and mode == "delay":
            labeldate += 6
        for row, bit in zip(matched, (8, 16)):
            base = orig[f"both/{bit}/{late}"]
            verify(key, row, base, mode, bit, late)
            assert first(row) == labeldate
            assert book(row)[labeldate - 1] // 8 & 24 == bit
            assert len(book(row)) == 78
            clk = 3 + row["books"][str(U)]["inlets"].index(CLOCK)
            assert plain(row)[:labeldate].count(clk) == (labeldate + 1) // 6
            if which == 1:
                assert plain(row) == plain(base) and plain(row, CLOCK) == plain(
                    base, CLOCK
                )
        assert difference(book(matched[0]), book(matched[1])) == labeldate
        assert plain(matched[0]) == plain(matched[1])
        measures = wave(matched[0])
        survives = which == 1 or mode == "restore"
        for arm in ("blank", "left", "right"):
            ctrl = group[f"{mode}/{arm}/0"]
            verify(key, ctrl, orig[arm], mode, 0, late)
            assert ctrl["event"]["qualified"] and matched[0]["event"]["qualified"]
            assert difference(plain(matched[0]), plain(ctrl)) == (
                43 + 6 * d if survives else None
            )
            assert all(v == 0 for _, v in wave(ctrl)[:11])
        if survives:
            assert measures[7 + d] == (46 + 6 * d, 1) and measures[8 + d][1] == -1
        else:
            assert all(val == 0 for _, val in measures[:11])


def main():
    data = archive(HERE / "books.json.gz")
    cross = archive(HERE / "crossed.json.gz")
    original = archive(HERE.parent / "books.json.gz")
    norm = "44/47/0/0"
    winners = []
    for late in (0, 1):
        rows = data["screen"][str(late)]
        base = original[norm][f"both/8/{late}"]
        path = base["witnesses"]["bit"][str(U)]
        assert len(rows) == len(path) == (17, 19)[late]
        for row, (u, j, v, _) in zip(rows, reversed(path)):
            assert row["gate"] == [u, sum(w % 8 < 3 for w in book(base, u)[:j]), v]
            verify(norm, row, base, "delay", 8, late)
        qualified = [r for r in rows if r["event"] and r["event"]["qualified"]]
        assert len(qualified) == (11, 9)[late]
        clean = [r for r in qualified if score(base, r) == (True, 6)]
        assert len(clean) == (0, 5)[late]
        if not late:
            assert all(score(base, r) == (False, 0) for r in qualified)
        winners.append(best(base, rows))
    assert winners == [[62793, 12, 63152], [63114, 15, 63205]]
    domains = {
        f"{key}/{late}" for key in (norm, "68/75/0/0", "68/75/0/1") for late in (0, 1)
    }
    assert set(data["held"]) == set(cross) == domains
    for domain in sorted(domains):
        key, which = domain.rsplit("/", 1)
        which = int(which)
        g = data["held"][domain]
        c = cross[domain]
        for late in (which, 1 - which):
            group = g.copy()
            if late != which:
                for mode in ("restore", "delay"):
                    for bit in (8, 16):
                        group[f"{mode}/both/{bit}"] = c[f"{mode}/{bit}"]
            expected = winners[which].copy()
            expected[1] += 3 * int(key[-1])
            assert all(row["gate"] == expected for row in group.values())
            for arm in ("both/8", "both/16", "blank/0", "left/0", "right/0"):
                a, b = (group[f"{mode}/{arm}"] for mode in ("restore", "delay"))
                for field in ("before", "hand", "stock", "open", "slot", "count"):
                    assert a["event"][field] == b["event"][field]
            panel(key, which, late, group, original[key])
        print(
            domain,
            "both source choices, two payloads, four launches and rescue passed.",
        )
    print(
        "63114 moves the later code one receiver tick; 62793 extinguishes the mechanical contrast."
    )


if __name__ == "__main__":
    assert __debug__
    main()
