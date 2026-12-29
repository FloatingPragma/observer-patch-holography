"""Recover the traveling difference from bids and dated paired payments, including the guide."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load, payment = OLD["load"], OLD["payment"]


def panel(data, chart):
    n, h = {}, {}
    for name, attempts in data.items():
        assert [z[0] for z in attempts] == [8] * (len(attempts) - 1) + [0]
        assert all(row[1] == {} for row in attempts[:-1])
        u, v, side = payment(attempts[-1][1], chart)
        assert str(u) == name and side < 3
        n[u] = 3 - len(attempts)
        h[u] = side
    return n, h


def route(book, start, chart):
    tickets = {int(k): deque(bytes.fromhex(v)) for k, v in book.items()}
    path = [start]
    while tickets.get(path[-1]):
        u = path[-1]
        side = tickets[u].popleft()
        assert side < 3
        v = chart[str(u)][0][side]
        r = tickets[v].popleft()
        assert 3 <= r < 6 and chart[str(v)][1][r - 3] == u
        path.append(v)
    assert not any(tickets.values())
    return path


def difference(view, reference, q, offset):
    n, h = view
    b, d = reference
    work = {u: n[u] - b[u] for u in n if n[u] != b[u]}
    signs = {}
    for u in n:
        table = offset.get(u, [0, 0, 0])
        charge = ((n[u] - b[u]) * q.get(u, 0) + table[h[u]] - table[d[u]]) % 3
        if charge:
            signs[u] = charge
    return work, signs, {u for u in h if h[u] != d[u]}


def suffix(book, prefix):
    assert all(book.get(k, "").startswith(v) for k, v in prefix.items())
    return {k: out for k, v in book.items() if (out := v[len(prefix.get(k, "")) :])}


def main():
    charge = load(OLD["CHARGE"] / "books.json.gz")
    q, off = run_path(str(OLD["CHARGE"] / "read.py"))["calibrate"](charge)
    data = load(HERE / "books.json.gz")
    sites, chart, rows = data["sites"], data["chart"], data["rows"]
    orig = load(OLD["STATIC"] / "books.json.gz")
    assert sites == orig["sites"] and len(rows) == 42
    ring = sites[:6]
    for i in (1, 3, 5):
        s, a, x, y, z = (ring[(i + k) % 6] for k in range(5))
        rx = sites[6 + (i + 2) % 6]
        ry = sites[6 + (i + 3) % 6]
        ra = sites[6 + (i + 1) % 6]
        rs = sites[6 + i]
        prev = ring[i - 1]
        source = {s, *chart[str(s)][0]}
        remote = {y, *chart[str(y)][0]}
        m = q[x]
        assert source.isdisjoint(remote) and a in source and x in remote
        assert q.get(a, 0) == q.get(y, 0) == q.get(rx, 0) == 0
        for field in (-1, 0, 1, 2):
            cases = {
                prep: rows[f"{i}/{field}/{prep}"]
                for prep in (
                    ("both", "bypass") if field == 2 else ("both", "bypass", "S", "A")
                )
            }
            ref = panel(cases["bypass"]["quiet"], chart)
            for prep, row in cases.items():
                if field in (-1, 1):
                    assert payment(row["field"], chart)[:2] == (
                        (x, y) if field > 0 else (y, x)
                    )
                else:
                    assert row["field"] == {}
                moved = ([(a, ra), (a, s)] if prep in ("both", "A") else []) + (
                    [(s, rs), (s, prev)] if prep in ("both", "S") else []
                )
                assert [payment(b, chart)[:2] for b in row["prep"]] == moved
                funds = ([a, a] if prep in ("both", "A") else [ra, s]) + (
                    [s, s] if prep in ("both", "S") else [rs, prev]
                )
                assert row["grants"] == funds and remote.isdisjoint(funds)
                quiet = panel(row["quiet"], chart)
                assert quiet[0] == {h: int(h in sites[:12]) for h in sites}
                if prep == "both":
                    assert difference(quiet, ref, q, off) == (
                        {},
                        {s: -q[s] % 3, a: m},
                        {s, a},
                    )
                homes = {
                    u
                    for u in (s, a)
                    if prep == "both" or prep == ("S" if u == s else "A")
                }
                assert difference(quiet, ref, q, off)[2] == homes
                mainflight = row["science"]
                full = route(mainflight["complete"], s, chart)
                if prep == "both":
                    expected = (
                        [s, a, x, rx]
                        if field == 1
                        else [s, a, x, y, z, y, ry]
                        if field == -1
                        else [s, a, x, y, x, rx]
                    )
                elif prep == "S":
                    expected = [s, a, ra]
                else:
                    expected = [s, rs]
                assert full[: len(expected)] == expected
                h = quiet[1].copy()
                assert len(mainflight["cuts"]) == len(full)
                for k, cut in enumerate(mainflight["cuts"]):
                    assert route(cut["book"], s, chart) == full[: k + 1]
                    if k:
                        u, v = full[k - 1 : k + 1]
                        assert chart[str(u)][0][h[u]] == v
                        h[u] = (h[u] + 1) % 3
                    state = panel(cut["panel"], chart)
                    assert state[1] == h and state[0] == {
                        u: n + int(u == full[k]) for u, n in quiet[0].items()
                    }
                    work, sign, changed = difference(state, ref, q, off)
                    assert work == {full[k]: 1}
                    if prep != "both":
                        continue
                    if k == 0:
                        assert sign == {a: m} and changed == {a, s}
                    if k == 1:
                        assert sign == {a: m} and changed == {a}
                    if k == 2:
                        assert sign == {x: m} and not changed
                        local = cases["bypass"]["localX"]
                        assert (
                            suffix(mainflight["complete"], cut["book"])
                            == local["complete"]
                        )
                        assert [r["panel"] for r in local["cuts"]] == [
                            r["panel"] for r in mainflight["cuts"][2:]
                        ]
                        assert all(
                            r["book"] == suffix(t["book"], cut["book"])
                            for r, t in zip(
                                local["cuts"], mainflight["cuts"][2:], strict=True
                            )
                        )
                    end = {-1: 6, 0: 4, 1: 2, 2: 4}[field]
                    if k >= 2:
                        affected = set(work) | set(sign) | changed
                        if k <= end:
                            assert source.isdisjoint(affected) and affected <= remote
                        elif field != 2:
                            assert not affected <= remote
                    if k == 3:
                        assert sign == {x: m}
                    if k == 4 and field in (0, 2):
                        assert sign == {x: 2 * m % 3, y: -m % 3}
                if prep == "both" and field == 2:
                    impact = row["impact"]
                    assert impact["prefix"] == mainflight["cuts"][2]["book"]
                    for label, trial in impact["arms"].items():
                        pulse = {"ring": y, "rim": rx}.get(label)
                        if pulse is None:
                            assert trial["incident"] == {}
                        else:
                            assert payment(trial["incident"], chart)[:2] == (pulse, x)
                        assert trial["clock"] == (1 + int(pulse is not None))
                        n, hand = panel(trial["price"], chart)
                        free = trial["work"]
                        assert [v[0] for v in free] == [0] * (
                            1 + int(label != "off")
                        ) + [8]
                        assert not free[-1][1] and n[x] == 2
                        n[x] = len(free)
                        prep_work, sign, _ = difference((n, hand), ref, q, off)
                        assert prep_work == {x: 1 + int(label != "off")}
                        predicted = {x: m} if label == "off" else {x: (2 * m) % 3}
                        if pulse is not None:
                            predicted[pulse] = -m % 3
                        assert sign == predicted
                        destinations = [y] if label == "off" else [y, rx]
                        assert [payment(t[1], chart)[:2] for t in free[:-1]] == [
                            (x, v) for v in destinations
                        ]
                        books = trial["outputs"]
                        assert set(map(int, books)) == {x, *destinations}
                        assert [
                            chart[str(x)][0][v] for v in bytes.fromhex(books[str(x)])
                        ] == destinations
                        for u in destinations:
                            (code,) = bytes.fromhex(books[str(u)])
                            assert 3 <= code < 6 and chart[str(u)][1][code - 3] == x
                        paid, _ = panel(trial["after"], chart)
                        assert paid[x] == 1 and all(paid[u] == 2 for u in destinations)
                    assert impact["arms"]["off"]["complete"] == suffix(
                        mainflight["complete"], impact["prefix"]
                    )
    print(
        "Three translated sources convey the entire nonzero signed reading and one work unit into a disjoint neighborhood."
    )
    print(
        "After two transfers every door and holding outside X has recovered; a direct release at X predicts every later work ticket."
    )
    print(
        "The two incident payers each deliver one work unit; X emits the same two ports and each payer retains a signed change."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
