"""Replay every home bid using the three local payees' receipts and the payer's words."""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = (
    HERE.parents[3]
    / "particle_identification/photon/charged_target/converted_pair/rest_probe"
)
REF = run_path(str(PROBE / "read.py"))
X, R, L, D = (REF[key] for key in ("X", "R", "L", "D"))
SITES = (X, R, L, D)


def price(home, trial, credit, debit):
    peers = REF["peers"](home)
    assert {int(u): c for u, c in trial["start"].items()} == {
        u: [credit[u], debit[u]] for u in [home, *peers]
    }
    issued = []
    totals = []
    assert len(trial["bids"]) == 5
    for book in trial["bids"]:
        payer = bytes.fromhex(book.get(str(home), ""))
        assert all(v in (0, 1, 2) for v in payer)
        paid = Counter(peers[door] for door in payer)
        receipts = {}
        for h, stream in book.items():
            u = int(h)
            if u == home:
                continue
            assert u in peers
            tape = bytes.fromhex(stream)
            assert tape and list(tape) == [3 + REF["inbound"](u).index(home)] * len(
                tape
            )
            receipts[u] = len(tape)
        assert paid == receipts
        issued.extend(payer)
        totals.append(len(issued))
    assert len(issued) >= 3 and all(
        b == (a + 1) % 3 for a, b in zip(issued, issued[1:])
    )
    assert set(issued[:3]) == {0, 1, 2}
    return next(bid for bid, n in enumerate(totals) if n >= 3)


def clearance(trial, site, credit, debit, empty):
    route = [] if empty else [site]
    assert trial["loss"] in (0, 1)
    words = {int(u): deque(bytes.fromhex(v)) for u, v in trial["words"].items()}
    lost = 0
    while route and words.get(route[-1]):
        u = route[-1]
        door = words[u].popleft()
        assert door in (0, 1, 2)
        v = REF["peers"](u)[door]
        route.append(v)
        debit[u] += 1
        if v // 2 % 257 == 139:
            lost += 1
            break
        assert words[v].popleft() == 3 + REF["inbound"](v).index(u)
        credit[v] += 1
    assert not any(words.values()) and route == trial["route"] and lost == trial["loss"]
    if not empty:
        count, last, amount = {
            R: (15, 33358365, 1),
            L: (13, 33358365, 1),
            D: (3, 32676879, 0),
        }[site]
        assert (len(route) - 1, route[-1], lost) == (count, last, amount)
    expected = {u: 3 for u in SITES}
    if site == D:
        expected[32676879] = 4 if empty else 3
    assert set(expected) == set(map(int, trial["end"]))
    x_bids = trial["end"][str(X)]["bids"]
    bid, word = next(
        (i, bytes.fromhex(frame[str(X)])[0])
        for i, frame in enumerate(x_bids)
        if str(X) in frame
    )
    assert (bid, REF["peers"](X)[word]) == (
        1,
        site if empty else {R: D, L: D, D: R}[site],
    )
    for u, n in expected.items():
        assert price(u, trial["end"][str(u)], credit, debit) == n


def main():
    load = REF["load"]
    flights = load(PROBE.parent / "paired_star.json.gz")["trials"]
    catches = load(PROBE.parent / "opened_x.json.gz")["flights"]
    native = load(HERE / "books.json.gz")
    cleared = load(HERE / "clearance.json.gz")
    measured = {}
    for sense in (-1, 1):
        past, counts, starting = REF["catch_books"](
            sense, "flight", X, flights, catches
        )
        assert counts == [5169 if sense == -1 else 5167] * 2
        for dest in (R, L, D):
            for case in ("optical", "direct", "vacant"):
                row = native[f"{sense}/{dest}/{case}"]
                credit = starting.copy() if case == "optical" else Counter()
                debit = credit.copy()
                if case == "optical":
                    debit[1940] += 1
                    debit[X] -= 1
                assert {h: row["past"][str(REF[h])] for h in ("X", "R", "L", "D")} == {
                    h: past[h] if case == "optical" else ""
                    for h in ("X", "R", "L", "D")
                }
                pairs = [(R, X)] + ([(X, dest)] if case != "vacant" else [])
                assert len(row["events"]) == len(pairs) and len(row["cuts"]) == 3
                census = []
                for k, cut in enumerate(row["cuts"]):
                    assert set(map(int, cut)) == set(SITES)
                    census.append(
                        tuple(price(u, cut[str(u)], credit, debit) for u in SITES)
                    )
                    if k < len(pairs):
                        a, b = pairs[k]
                        assert row["events"][k] == REF["observe"](a, b, credit)
                        debit[a] += 1
                measured[sense, dest, case] = census
                final = cleared[f"{sense}/{dest}"][case]
                clearance(final, dest, credit, debit, case == "vacant")
                if case == "direct":
                    real = native[f"{sense}/{dest}/optical"]
                    for a, b in zip(real["cuts"], row["cuts"], strict=True):
                        assert all(a[u]["bids"] == b[u]["bids"] for u in a)
                    opt = cleared[f"{sense}/{dest}"]["optical"]
                    assert final["words"] == opt["words"]
                    assert all(
                        q["bids"] == opt["end"][u]["bids"]
                        for u, q in final["end"].items()
                    )
    for sense in (-1, 1):
        for dest in (R, L, D):
            main, empty, direct = (
                measured[sense, dest, c] for c in ("optical", "vacant", "direct")
            )
            assert main == direct
            pre, impact, post = main
            assert tuple(b - a for a, b in zip(pre, impact)) == (-1, 0, 0, 0)
            assert tuple(a - b for a, b in zip(pre, post)) == tuple(
                int(u == dest) for u in SITES
            )
            assert tuple(a - b for a, b in zip(empty[0], pre)) == (1, 0, 0, 0)
            assert empty[1] == empty[2]
            assert tuple(a - b for a, b in zip(empty[2], post)) == tuple(
                int(u == dest) for u in SITES
            )
            assert measured[1, dest, "optical"] == measured[-1, dest, "optical"]
    assert len(native) == 18 and len(cleared) == 6
    for dest in (R, L, D):
        print(
            f"1940 optical, exit {dest}, (X,R,L,D) 3-payee prices:",
            *measured[1, dest, "optical"],
        )
    print(
        "Matched direct loading reproduces all bids' threshold prices; relative to the probed vacancy, the single-grant advantage moves from X to the exit."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
