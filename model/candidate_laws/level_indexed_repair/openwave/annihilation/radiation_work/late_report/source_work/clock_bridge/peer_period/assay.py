"""Test whether the dates of two payments reveal what funded the sender."""

import argparse
from array import array
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BRIDGE = run_path(str(HERE.parent / "read.py"))
READER, FREE = BRIDGE["READER"], BRIDGE["FREE"]
ARCHIVE = HERE / "assay-books.json.gz"
RELAY = (4, 1, 2, 9, 18, 7)
CASES = ("free", "one-grant", "two-grants", "stock", "short")


def source():
    flights = READER["load"](FREE / "held-books.json.gz")["1503/11"]["flights"]
    sites = READER["site_books"](1503, 11)
    reader = READER["Reader"](sites)
    for flight in flights[:41]:
        path, legs = reader.read(flight, 47)
    return sites, flights, path, legs


def acquire():
    lab = run_path(str(FREE / "acquire.py"))
    attempt = run_path(
        str(BRIDGE["LAW"] / "openwave/charge_profile/nested/acquire.py")
    )["mounted"]
    _, flights, path, legs = source()
    a = replace(lab["prepare"](202, seed=1503, stock=4, reverse_priority=True), bea=13)
    survey = lab["Settlement"](a).advance()
    bank = lab["settle"](survey, lab["grants"](11, lab["PAIRS"], "location"))
    assert (
        lab["since"](bank, lab["checkpoint"](survey))
        == (lab["source_archive"](1503)["modes"]["location"]["runs"]["11"]["words"])
    )
    bank = lab["reserve"](bank, {47: 41})
    for raw in flights[:40]:
        before = lab["checkpoint"](bank)
        lab["advance_reserved"](bank, [47])
        assert lab["since"](bank, before) == raw
    lab["advance_reserved"](bank, [47], limit=0)
    cut = lab["checkpoint"](bank)
    lab["pay"](bank, array("i", [47]))
    assert legs[1][0] == (26, 2, 660)
    prefix = {str(h): bank.words(h).tobytes().hex() for h in (13, 26)}
    second = next(i for i, (t, _, _) in enumerate(legs) if t == (26, 2, 661))
    midway = next(i for i, (t, _, _) in enumerate(legs) if t == (26, 1, 660))

    def fund(b, money):
        fork = lab["reserve"](b, money)
        lab["advance_reserved"](fork, money, limit=0)
        return fork

    def pay(b, payers):
        start = lab["checkpoint"](b)
        lab["pay"](b, array("i", payers))
        return lab["since"](b, start)

    def price(b):
        test = fund(b, {26: 1, 45: 3})
        begin = lab["checkpoint"](test)
        for _ in range(4):
            if attempt(test, 26) not in (0, 8):
                raise RuntimeError("Failed local task assay")
        work = lab["since"](test, begin)
        return {"work": work, "close": pay(test, [45] * 3)}

    arms = {}
    for case in CASES:
        b = fund(bank, {26: 2} if case == "stock" else {})
        first = pay(b, [26])
        opening = price(b)
        if case == "free":
            middle = pay(b, path[2 : second + 1])
        elif case == "one-grant":
            before = lab["checkpoint"](b)
            pay(b, path[2:midway])
            b = fund(b, {26: 1})
            pay(b, [26, 26])
            middle = lab["since"](b, before)
        else:
            before = lab["checkpoint"](b)
            pay(b, [13])
            dose = {"two-grants": 2, "stock": 0, "short": 1}[case]
            b = fund(b, {26: dose})
            for _ in range(3):
                if attempt(b, 26) not in (0, 8):
                    raise RuntimeError("Failed turn at 26")
            middle = lab["since"](b, before)
        closing = price(b)
        # A separate copy closes the receipt window even if the last pulse is missing.
        marker = pay(fund(b, {24: 3}), [24] * 3)
        row = dict(
            first=first, opening=opening, middle=middle, closing=closing, marker=marker
        )
        if case != "short":
            report = fund(b, {u: 3 for u in RELAY})
            stages = [pay(report, [13])]
            stages.extend(pay(report, [u] * 3) for u in RELAY)
            credit = int(report.credit[0])
            row.update(relay=stages, at0=[credit, int(report.front[0, credit - 1])])
        arms[case] = row
    pay(bank, path[1:-1])
    assert lab["since"](bank, cut) == flights[40]
    return {"prefix": prefix, "arms": arms}


def check(data):
    sites, flights, _, legs = source()

    def traffic(raw):
        return BRIDGE["bilateral"](raw, sites)

    def count(raw, u, v):
        return sum(n for (s, d, _), n in traffic(raw).items() if (s, d) == (u, v))

    def holding(window):
        tasks = traffic(window["work"])
        assert all(sender == 26 for sender, _, _ in tasks)
        issued = sum(tasks.values())
        assert 0 < issued < 4 and count(window["close"], 45, 26) == 1
        return issued

    assert set(data["arms"]) == set(CASES)
    assert legs[0][2][::2] == (26, 1975)
    for h in (13, 26):
        tape = bytes.fromhex(data["prefix"][str(h)])
        assert sum(w % 8 >= 3 for w in tape) == {13: 1981, 26: 1975}[h]
        history = "".join(f.get(str(h), "") for f in flights[:40])
        assert tape.hex().endswith(history + (flights[40]["26"][:2] if h == 26 else ""))
        assert len(tape) == {13: 3965, 26: 3952}[h]

    # Reconstruct the complete ordinary interval from the original independent archive.
    last = next(i for i, leg in enumerate(legs) if leg[0] == (26, 2, 661))

    def lengths(segment):
        return Counter(
            end[0] for _, sent, received in segment for end in (sent, received) if end
        )

    offsets, sizes = lengths(legs[:2]), lengths(legs[2 : last + 1])
    expected = {
        str(h): flights[40][str(h)][2 * offsets[h] : 2 * (offsets[h] + n)]
        for h, n in sizes.items()
    }
    assert expected == data["arms"]["free"]["middle"]
    actual = {}
    for case, row in data["arms"].items():
        first, mid = row["first"], row["middle"]
        assert count(first, 26, 13) == 1 and count(mid, 13, 26) == 1
        assert count(row["marker"], 24, 13) == 1
        before, after = holding(row["opening"]), holding(row["closing"])
        paid = sum(n for (s, _, _), n in traffic(mid).items() if s == 26)
        receipts = sum(n for (_, d, _), n in traffic(mid).items() if d == 26)
        grants = paid - receipts + after - before
        complete = count(mid, 26, 13)
        stamp = None
        if complete:
            assert complete == 1 and paid == 3
            assert (
                first["13"] + mid["13"]
                == data["arms"]["free"]["first"]["13"] + expected["13"]
            )
            # The first report is 13’s next issue, on its second pulse.
            # Even if subsequent auxiliary work reaches another station,
            # only receipts can advance 13’s own date.
            for step, h, v in zip(row["relay"], (13, *RELAY), (*RELAY, 0), strict=True):
                assert count(step, h, v) == 1
                if h != 13:
                    assert all(sender != 13 for sender, _, _ in traffic(step))
            stamp = 1975 + receipts
            assert row["at0"] == [1937, 1983]
        else:
            assert case == "short" and paid == 2 and "at0" not in row
        actual[case] = (complete, before, after, receipts, grants, stamp)
    assert actual == {
        "free": (1, 1, 1, 3, 0, 1978),
        "one-grant": (1, 1, 1, 2, 1, 1977),
        "two-grants": (1, 1, 1, 1, 2, 1976),
        "stock": (1, 3, 1, 1, 0, 1976),
        "short": (0, 1, 1, 1, 1, None),
    }
    return actual


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--acquire", action="store_true")
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__ or args.record and not args.acquire:
        p.error("Enable assertions. Recording requires acquisition.")
    if args.acquire:
        observed = acquire()
        if args.record:
            check(observed)
            with ARCHIVE.open("xb") as out:
                out.write(
                    gzip.compress(
                        json.dumps(
                            observed, sort_keys=True, separators=(",", ":")
                        ).encode(),
                        mtime=0,
                    )
                )
        assert observed == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    print(check(json.loads(gzip.decompress(ARCHIVE.read_bytes()))))
