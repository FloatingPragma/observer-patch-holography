"""Price one free payout along the two gravity-clock journeys on 1503/11."""

import argparse
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
FREE = LAW / "experiments/transverse_survey/reciprocal_beams/boundary_range/free_return"
READER = run_path(str(FREE / "read.py"))
PACK = HERE / "books.json.gz"
PILOT = {0: 7, 47: 70, 26: 45, 13: 24}
CREDITS = {(0, 1932), (0, 1933), (0, 1934), (47, 1908), (26, 1966), (13, 1974)}


def source():
    sites = READER["site_books"](1503, 11)
    reader = READER["Reader"](sites)
    flights = READER["load"](FREE / "held-books.json.gz")["1503/11"]["flights"]
    for flight in flights[:36]:
        path, legs = reader.read(flight, 47)
    cuts = {
        i: (r[0], r[2])
        for i, (_, _, r) in enumerate(legs, 1)
        if r and (r[0], r[2]) in CREDITS
    }
    assert len(cuts) == len(CREDITS)
    assert path[1907:1910] == [0, 7, 0]
    assert [cuts[i] for i in (1907, 1909, 2583)] == [(0, 1932), (0, 1933), (0, 1934)]
    assert path[2106:2110] == [47, 26, 13, 4]
    visits = [(r[0], r[2]) for _, _, r in legs[2105:2182] if r and r[0] in (47, 13)]
    assert visits == [(47, 1908), (13, 1974), (13, 1975), (13, 1976), (47, 1909)]
    return sites, flights, path, legs, cuts


def acquire():
    lab = run_path(str(FREE / "acquire.py"))
    mounted = run_path(str(LAW / "openwave/charge_profile/nested/acquire.py"))[
        "mounted"
    ]
    sites, flights, path, legs, cuts = source()
    cold = lab["Settlement"](
        lab["prepare"](202, seed=1503, stock=4, reverse_priority=True)
    ).advance()
    base = lab["settle"](cold, lab["grants"](11, lab["PAIRS"], "location"))
    source_words = lab["source_archive"](1503)["modes"]["location"]["runs"]["11"][
        "words"
    ]
    assert lab["since"](base, lab["checkpoint"](cold)) == source_words
    bank = lab["reserve"](base, {47: 36})
    for flight in flights[:35]:
        begin = lab["checkpoint"](bank)
        lab["advance_reserved"](bank, [47])
        assert lab["since"](bank, begin) == flight

    def probe(parent, stations, gift):
        # With all other service parked, each station gets two legal attempts.
        # The funded neighbours close the window only after the task attempts.
        pilots = [PILOT[h] for h in stations]
        funds = {p: 3 for p in pilots}
        if gift is not None:
            funds[gift] = 1
        b = lab["reserve"](parent, funds)
        lab["advance_reserved"](b, funds, limit=0)
        before = lab["checkpoint"](b)
        for h in stations:
            for _ in range(2):
                code = mounted(b, h)
                if code not in (0, 8):
                    raise RuntimeError(f"Native service returned {code} at {h}")
        task = lab["since"](b, before)
        closing = lab["checkpoint"](b)
        for p in pilots:
            lab["pay"](b, array("i", [p] * 3))
        return dict(task=task, closing=lab["since"](b, closing))

    stages = {"source-off": probe(bank, (47, 13), None)}
    direct_pages = {}
    begin = lab["checkpoint"](bank)
    lab["advance_reserved"](bank, [47], limit=0)
    events = set()
    for i in cuts:
        events.update((i - 1, i, i + 1))
    previous = 0
    witnesses = {}
    for at in sorted(events):
        # On this free single-grant track only one payer is solvent at each cut.
        lab["pay"](bank, array("i", path[previous:at]))
        previous = at
        for i, (h, credit) in cuts.items():
            delta = at - i
            if abs(delta) > 1:
                continue
            assert int(bank.credit[h]) == credit - (delta == -1)
            kind = {-1: "before", 0: "received", 1: "forwarded"}[delta]
            name = f"{h}/{credit}/{kind}"
            witnesses[name] = [probe(bank, (h,), None), probe(bank, (h,), h)]
        if at in (2106, 2108):
            label = "at-47" if at == 2106 else "at-13"
            stages[label] = probe(bank, (47, 13), None)
            if at == 2106:
                stages["at-47+local-13"] = probe(bank, (47, 13), 13)
            # 4's complete pre-task notebook is identical on both cuts.
            direct_pages[label] = bank.words(4).tobytes().hex()
    lab["pay"](bank, array("i", path[previous:-1]))
    assert lab["since"](bank, begin) == flights[35]
    assert direct_pages["at-47"] == direct_pages["at-13"]
    return dict(witnesses=witnesses, stages=stages, prefixAt4=direct_pages["at-13"])


def bilateral(books, sites):
    sent, received = Counter(), Counter()
    for raw, tape in books.items():
        h, words = int(raw), bytes.fromhex(tape)
        for word in words:
            direction, mark = word % 8, word // 8
            if direction < 3:
                sent[h, sites[h]["near"][direction], mark] += 1
            else:
                v = sites[h]["priority"][direction - 3]
                received[v, h, mark] += 1
    assert sent == received
    return sent


def verify():
    data = READER["load"](PACK)
    sites, flights, path, legs, cuts = source()

    def count(arm, stations):
        movements = bilateral(arm["task"], sites)
        closure = bilateral(arm["closing"], sites)
        for h in stations:
            p = PILOT[h]
            assert {v for u, v, _ in closure if u == p} == set(sites[p]["near"])
            assert len(bytes.fromhex(arm["closing"][str(h)])) == 1
            assert sum(n for (u, v, _), n in closure.items() if u == p and v == h) == 1
        assert sum(closure.values()) == 3 * len(stations)
        assert {u for u, _, _ in movements} <= set(stations)
        return Counter(
            {
                h: sum(n for (u, _, _), n in movements.items() if u == h)
                for h in stations
            }
        )

    for i, (h, credit) in cuts.items():
        for kind, expect in (("before", 0), ("received", 1), ("forwarded", 0)):
            nominal, extra = data["witnesses"][f"{h}/{credit}/{kind}"]
            assert (count(nominal, (h,))[h], count(extra, (h,))[h]) == (
                expect,
                expect + 1,
            )
        before = data["witnesses"][f"{h}/{credit}/before"][1]["task"]
        received = data["witnesses"][f"{h}/{credit}/received"][0]["task"]
        # Paying a local unit before arrival may mimic even the payload.
        assert before == received
        assert set(received) == {str(h), str(path[i + 1])}
        assert bytes.fromhex(received[str(h)])[0] % 8 == legs[i][0][1]
    assert len(data["witnesses"]) == 18
    assert set(data["stages"]) == {"source-off", "at-47", "at-47+local-13", "at-13"}
    for label, values in (
        ("source-off", (0, 0)),
        ("at-47", (1, 0)),
        ("at-47+local-13", (1, 1)),
        ("at-13", (0, 1)),
    ):
        result = count(data["stages"][label], (47, 13))
        assert (result[47], result[13]) == values
    ordinary = data["stages"]["at-13"]["task"]
    parked = data["stages"]["at-47+local-13"]["task"]
    assert ordinary["4"] == parked["4"] and len(bytes.fromhex(ordinary["4"])) == 1
    assert legs[2108][2] == (4, 3911, 1954)
    prefix = bytes.fromhex(data["prefixAt4"])
    assert len(prefix) == 3910 and sum(w % 8 >= 3 for w in prefix) == 1953
    start = sites[4]["credit"] + sites[4]["debit"]
    complete = "".join(f.get("4", "") for f in flights[:35])
    words_before = sum((s[0] == 4) + bool(r and r[0] == 4) for _, s, r in legs[:2106])
    tail = flights[35]["4"][: 2 * words_before]
    assert prefix[start:].hex() == complete + tail
    return ordinary["4"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.record and not args.acquire):
        parser.error("Use assertions; --record requires --acquire")
    if args.acquire:
        data = acquire()
        if args.record:
            with PACK.open("xb") as fp:
                fp.write(
                    gzip.compress(
                        json.dumps(
                            data, separators=(",", ":"), sort_keys=True
                        ).encode(),
                        mtime=0,
                    )
                )
        assert data == READER["load"](PACK)
    word = verify()
    print(
        f"36 clocked work comparisons and four two-site controls verified; 4 receives {word}."
    )
