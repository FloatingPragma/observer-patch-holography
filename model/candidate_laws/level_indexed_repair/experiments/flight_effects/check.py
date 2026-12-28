"""Check the finite preparation/measurement table from observer records alone."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "observer_trials"))
from tickets import follow

SOURCE = "82dc8f5652a98deb4c30e5944504030641749fd422477c60a52104d55600417c"
ENSEMBLES = ((0, 31), (1, 30))
FULL_SETTINGS = (5, 11, 13, 27, 29, 35)
READING = "latestForeignCredit"


def canon(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def check():
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SOURCE
    data = json.loads(raw)
    menus = data["menus"]
    assert len(menus) == 75 and len({canon(m) for m in menus}) == 75
    assert all(
        sorted(u for batch in m for u in batch) == [15, 16, 26, 27] for m in menus
    )
    assert all((len(m) == 4) == (i < 24) for i, m in enumerate(menus))
    journals = data["priorJournals"]
    for key, book in journals.items():
        assert sha256(canon(book)).hexdigest() == key
        assert [e["version"] for e in book] == list(range(194))
    flight = follow(dict(grants=[data["launch"]], local=data["books"]), 40, 21)
    route = flight["route"]
    assert flight["end"] == "collection" and len(route) == 13
    assert [h["issue"]["site"] for h in route] == [
        21,
        6,
        9,
        6,
        21,
        32,
        25,
        8,
        25,
        26,
        17,
        26,
        37,
    ]
    receives = [h for h in route if h["receipt"] and h["receipt"]["site"] == 8]
    assert len(receives) == 1
    payment = receives[0]
    assert (
        payment["issue"]["ticket"],
        payment["issue"]["version"],
        payment["issue"]["credit"],
    ) == ((25, 2, 28), 165, 81)
    assert (payment["receipt"]["version"], payment["receipt"]["credit"]) == (194, 96)

    observations = {
        int(r): {v["menu"]: v for v in rows} for r, rows in data["observations"].items()
    }
    assert set(observations) == set(range(1, 38, 2))
    frozen = {}
    for reporter, table in observations.items():
        assert set(table) == (
            set(range(75)) if reporter in FULL_SETTINGS else {0, 1, 30, 31}
        )
        for row in table.values():
            e = row["first"]
            assert row["payment"] == [25, 2, 28]
            assert (
                e["version"] == 194
                and e["clock"]["credit"] == 96
                and e["kind"] == "credit"
            )
            assert (
                e["contact"] == [["12", 1], 2, 28]
                and e["owner"] == ["4", 0]
                and e["peer"] == ["12", 1]
            )
            # With 25 named as reporter it is the direct payer, so the
            # native protocol also acknowledges that peer's first door.
            if "peerFirstGateway" in e:
                assert reporter == 25 and e["peerFirstGateway"] == 0
            signature = {
                k: v for k, v in e.items() if k not in (READING, "peerFirstGateway")
            }
            if not frozen:
                frozen = signature
            assert signature == frozen
            before = journals[row["prior"]]
            last = next(e for e in reversed(before) if e["kind"] == "credit")
            assert row["priorLatest"] == last[READING]

    profiles = []
    for i in range(len(menus)):
        _, eleven, thirteen, _, twenty_nine, thirty_five = profile = tuple(
            observations[r][i]["first"][READING] for r in FULL_SETTINGS
        )
        assert (thirteen == 93) == (eleven == 102)
        assert (thirteen == 95) == (twenty_nine == 79)
        assert (thirteen == 94) == (thirty_five == 54)
        profiles.append(profile)
    serial, batched = set(profiles[:24]), set(profiles[24:])
    assert len(serial) == 5 and len(batched) == 6 and serial < batched
    additional = (102, 102, 93, 80, 78, 55)
    assert batched - serial == {additional} and profiles.count(additional) == 8
    # Distinct deterministic rows require disjoint supports for a fixed-device quantum encoding.
    chosen = (26, 3, 1, 7, 16, 0)
    assert len(set(profiles[i] for i in chosen)) == 6
    assert all(
        any(profiles[i][k] != profiles[j][k] for k in range(6))
        for i, j in combinations(chosen, 2)
    )

    # Same complete preflight book, then a ternary message at a single new payment.
    selected = (6, 7, 31)
    ternary = [observations[13][i] for i in selected]
    assert len({v["prior"] for v in ternary}) == 1
    assert [v["first"][READING] for v in ternary] == [95, 94, 93]
    assert [v["priorLatest"] for v in ternary] == [93, 93, 93]

    # In each physically possible setting, compare the full multiset, not just its average.
    distinguishes = []
    for reporter, table in observations.items():

        def counts(project):
            return [Counter(project(table[i]) for i in group) for group in ENSEMBLES]

        for project in (lambda r: r["prior"], lambda r: canon(r["first"])):
            left, right = counts(project)
            assert left == right
        left, right = counts(lambda r: (r["prior"], canon(r["first"])))
        if left != right:
            distinguishes.append(reporter)
            assert left.keys().isdisjoint(right)
    assert distinguishes == [13]
    pair = []
    for group in ENSEMBLES:
        pairs = []
        for i in group:
            r = observations[13][i]
            previous = journals[r["prior"]][188]
            assert previous["kind"] == "credit" and previous["clock"]["credit"] == 93
            pairs.append((previous[READING], r["first"][READING]))
        pair.append(pairs)
    assert pair == [[(93, 95), (92, 93)], [(93, 93), (92, 95)]]


def frame(label, observer, clock, substrate, reading, values=()):
    return dict(
        label=label,
        observer=observer,
        clock=clock,
        substrate=substrate,
        reading=reading,
        values=[dict(label=k, value=v) for k, v in values],
    )


def replay():
    return dict(
        id="flight-effects",
        title="What one arrival and an earlier clock entry distinguish",
        rows=["OW-04"],
        preparation="Whole Level 0, seed 1559, opening stock four. Give 15, 16, 26 and 27 one unit each, changing their order and grouping. Clear between batches. Release one unit at 21.",
        scope="Observer 8 reads clock history on the same paid flight. The six-setting response constrains models of the preparation and apparatus together. Intrinsic matter dimension, relative phase and general Born probabilities remain open.",
        frames=[
            frame(
                "One free route for every preparation",
                "Observer 21 and the paid neighbours",
                "21’s grant through collection at station 37’s outlet",
                "One cleared bank receives a single unit at 21. Every working payment matches its receipt at the other end.",
                "All 502 windows reproduce the same compact ticket records, including the 13th payment into collection.",
                [("Payments", "13"), ("Launch", "21"), ("Collector payer", "37")],
            ),
            frame(
                "8 receives the same physical payment",
                "Observers 25 and 8",
                "25 credit 81, entry 165 → 8 credit 96, entry 194",
                "At flight payment 7, station 25 pays through its side 2, ordinal 28. Observer 8 receives labels 31.",
                "The payer, local dates and packed word coincide. A selected remote clock mark can differ.",
                [("Ticket", "25 / 2 / 28"), ("Packed receipt", "253")],
            ),
            frame(
                "One report identifies three preparations",
                "Observer 8 reading clock 13",
                "8 entry 193 through credit 96, entry 194",
                "Three grant schedules give 8 the same entire earlier notebook. Each then delivers one different report on the common ticket.",
                "Reading 93, 94 or 95 identifies which of the three schedules was used. With equal enrollment, an isolated qubit with one fixed detector could succeed at most two times in three.",
                [
                    ("Prior latest", "93"),
                    ("New reports", "93, 94, 95"),
                    ("Native successes", "3 of 3"),
                ],
            ),
            frame(
                "Three predictions survive new grant timings",
                "Observer 8 in four clock placements",
                "8 credit 96, entry 194",
                "The 24 serial preparation orders predict which separately placed clock tests will agree. Test the other 51 schedules, which include simultaneous grants.",
                "13 reading 93 matches 11 reading 102. Its 95 matches 29 reading 79. Its 94 matches 35 reading 54.",
                [("New tests", "153 of 153"), ("New preparations", "51")],
            ),
            frame(
                "Every separate reading agrees",
                "Observer 8 with each working odd clock",
                "Complete earlier notebook through entry 193 and incoming report at entry 194",
                "Prepare each of two scheduled alternatives once in each enrollment. Re-run each ensemble with each of the 19 possible reporter clocks.",
                "Every placement gives identical distributions of the earlier notebook and of the new mark considered separately.",
                [("Clock placements", "19 of 19"), ("Cases per ensemble", "2")],
            ),
            frame(
                "8 compares two entries in its own book",
                "Observer 8 reading clock 13",
                "8 credit 93, entry 188 paired with credit 96, entry 194",
                "Retain both marks on each enrolled trial. The pairing distinguishes whether the earlier preparation grants were grouped and ordered together in the first or second way.",
                "The first ensemble gives (93,95) or (92,93). The second gives (93,93) or (92,95). All four pairs are different.",
                [
                    ("Distinguishing placement", "13 only"),
                    ("Correct on enrolled histories", "4 of 4"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-replay", action="store_true")
    args = parser.parse_args()
    check()
    result = replay()
    out = HERE / "replay.json"
    if args.write_replay:
        out.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    else:
        assert result == json.loads(out.read_text())
    print(
        "502 native windows; 13 identical payments; 3 held event relations on 51 new preparations; six distinct deterministic profiles; only reporter 13 distinguishes the paired notebooks in 19 placements."
    )
