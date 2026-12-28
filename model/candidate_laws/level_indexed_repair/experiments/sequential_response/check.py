"""Verify the optional transported sign and all compatible return identities from paid books."""

import argparse
from functools import lru_cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
sys.path.insert(0, str(CANDIDATE / "observer_trials"))
from tickets import books, follow

HOME = 2


def readings(row):
    credit = row["credit"]
    date = credit + row["debit"]
    marks = []
    for i, b in enumerate(bytes.fromhex(row["words"]), date + 1):
        if (b & 7) >= 3:
            credit += 1
            marks.append(
                dict(credit=credit, entry=i, plus=(b & 7) == 3, marked=bool(b & 128))
            )
    return marks


def lineage_options(local, grants, sink, start):
    """All possible next home arrivals for one named grant with anonymous service."""
    ledger, matched = books(dict(local=local, grants=grants), sink)

    @lru_cache(None)
    def at(u, i):
        assert i < len(ledger[u])
        ev = ledger[u][i]
        assert ev["before"] >= 1
        if ev["op"] >= 3:  # Another unit arrives while this one waits.
            return at(u, i + 1)
        # The individual either pays now, or waits while another held unit pays.
        outcomes = set()
        dest = ev["peer"]
        if dest == sink:
            outcomes.add(("collected",))
        else:
            v, j, _ = matched[ev["ticket"]]
            assert v == dest
            r = ledger[v][j]
            if v == HOME:
                outcomes.add((r["credit"], r["op"], r["peer"]))
            else:
                outcomes.update(at(v, j + 1))
        if ev["before"] >= 2:
            outcomes.update(at(u, i + 1))
        return frozenset(outcomes)

    return sorted(at(start, 0), key=str)


def monitor(exposure):
    q, d = exposure["query"], exposure["donor"]
    arms = exposure["settings"]
    base = arms["disabled"]["sites"]
    evidence = {}
    for setting, arm in arms.items():
        frame = arm["sites"]
        original = follow(dict(local=frame, grants=[q]), exposure["sink"], q)
        assert original["end"] == "collection"
        trace = original["route"]
        r = readings(frame[str(HOME)])
        assert 2 * len(trace) - 1 == sum(
            len(bytes.fromhex(h["words"])) for h in frame.values()
        )
        for u, row in frame.items():
            assert {k: v for k, v in row.items() if k != "words"} == {
                k: v for k, v in base[u].items() if k != "words"
            }
            assert bytes(b & 127 for b in bytes.fromhex(row["words"])) == bytes.fromhex(
                base[u]["words"]
            )
        homes = [
            (k, t)
            for k, t in enumerate(trace)
            if t["receipt"] and t["receipt"]["site"] == HOME
        ]
        assert [t["receipt"]["credit"] for k, t in homes] == [e["credit"] for e in r]
        expected_fire = len(r) >= 2 and (
            setting == "positive"
            and r[1]["plus"]
            or setting == "complement"
            and not r[1]["plus"]
        )
        if len(r) >= 2:
            trigger = arm["trigger"]
            assert (
                trigger["positive"] == r[1]["plus"]
                and trigger["fired"] == expected_fire
            )
            assert (trigger["entry"], trigger["credit"]) == (
                r[1]["entry"],
                r[1]["credit"],
            )
        else:
            assert arm["trigger"] is None
        marked_from = homes[1][0] + 1 if expected_fire else len(trace)
        first_remote = None
        for i, leg in enumerate(trace):
            e = leg["issue"]
            row = frame[str(e["site"])]
            index = e["version"] - row["credit"] - row["debit"] - 1
            marked = bool(bytes.fromhex(row["words"])[index] & 128)
            assert marked == (i >= marked_from)
            # tickets.books checks both values on every nonterminal leg.
            if i == marked_from and leg["receipt"]:
                got = leg["receipt"]
                first_remote = [got["site"], got["credit"], got["version"]]
        assert all(
            x["marked"] == (bool(expected_fire) and j >= 2) for j, x in enumerate(r)
        )
        evidence[setting] = {
            "firstIndependentWitness": first_remote,
            "firstThree": r[:3],
            "paidTransfers": len(trace),
        }
    funded = exposure["funded"]
    counter = None
    if funded and "pair" in funded:
        grants = [funded["originalAt"], HOME]
        counter = {}
        for k, u in zip(("original", "reference"), grants):
            options = lineage_options(funded["suffix"], grants, exposure["sink"], u)
            counter[k] = options
            if funded["pair"][k]["firstReturn"]:
                first = funded["pair"][k]["firstReturn"]
                assert options == [(first["credit"], first["op"], first["peer"])]
        source = arms["positive"]["sites"]
        after = readings(source[str(HOME)])[2:3]
        assert after == funded["late"]
        assert funded["own"] == readings(funded["suffix"][str(HOME)])[:3]
        assert funded["lateTerminalStock"] == funded["activeTerminalStock"]
        counter["firstAtHome"] = funded["own"][:3]
    return dict(
        seed=exposure["seed"],
        donor=d,
        query=q,
        observed=evidence,
        activeControl=counter,
    )


def findings(rows):
    labels = {f"{r['seed']}/{r['query']}/{r['donor']}": monitor(r) for r in rows}
    assert len(labels) == 24
    groups = {}
    for seed in (1478, 1477):
        for query in (2, 1, 7):
            group = [labels[f"{seed}/{query}/{d}"] for d in (9, 4, 25, 12)]
            checks = {}
            for setting in ("disabled", "positive", "complement"):
                reads = [r["observed"][setting]["firstThree"] for r in group]
                masks = [len(s) for s in reads]
                comparisons = [
                    [
                        sum(s[i]["plus"] == s[j]["plus"] for s in reads if len(s) > j),
                        sum(len(s) > j for s in reads),
                    ]
                    for i, j in ((0, 1), (1, 2), (0, 2))
                ]
                for s in reads:
                    if len(s) == 3:
                        expected = {
                            "disabled": False,
                            "positive": s[1]["plus"],
                            "complement": not s[1]["plus"],
                        }[setting]
                        assert s[2]["marked"] == expected
                checks[setting] = dict(
                    coverage=[sum(n >= i for n in masks) for i in (1, 2, 3)],
                    adjacent12_adjacent23_endpoints=comparisons,
                )
            assert checks["positive"] == checks["complement"] == checks["disabled"]
            groups[f"{seed}/{query}"] = checks["disabled"]
    target = [labels[f"1478/2/{d}"] for d in (9, 4, 25, 12)]
    assert groups["1478/2"]["adjacent12_adjacent23_endpoints"] == [
        [3, 4],
        [0, 4],
        [1, 4],
    ]
    assert groups["1478/1"]["adjacent12_adjacent23_endpoints"] == [
        [0, 4],
        [3, 4],
        [1, 4],
    ]
    assert groups["1478/7"]["adjacent12_adjacent23_endpoints"] == [
        [4, 4],
        [3, 4],
        [3, 4],
    ]
    assert sum(r["observed"]["disabled"]["paidTransfers"] for r in target) == 441
    old = [r["observed"]["positive"]["firstThree"][2]["plus"] for r in target]
    original = [
        [
            opt[0] != "collected" and opt[1] == 3
            for opt in r["activeControl"]["original"]
        ]
        for r in target
    ]
    assert all(len(set(o)) == 1 for o in original)
    new = [o[0] for o in original]
    assert old == [True, True, False, True] and new == [False, True, False, True]
    assert set(target[0]["activeControl"]["original"]) == {
        (101, 4, 7),
        (102, 5, 13),
        ("collected",),
    }
    assert [a["plus"] for a in target[0]["activeControl"]["firstAtHome"]] == [
        False,
        False,
        True,
    ]
    for d in (9, 12):
        case = labels[f"1477/1/{d}"]["activeControl"]
        assert case["original"] == [("collected",)] and case["reference"] == [
            (101, 5, 13)
        ]
        assert case["firstAtHome"][0]["marked"]
    return {
        "groups": groups,
        "primaryOriginalReturnsPlus": {"deferred": old, "active": new},
        "arms": labels,
    }


def replay(result):
    target = result["arms"]["1478/2/9"]
    disabled = target["observed"]["disabled"]["firstThree"]
    a, b, c = [r["credit"] for r in disabled]
    foreign, stamp, entry = target["observed"]["complement"]["firstIndependentWitness"]
    cohort = result["primaryOriginalReturnsPlus"]

    def frame(label, substrate, observer, clock, reading, pairs):
        return dict(
            label=label,
            substrate=substrate,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in pairs],
        )

    frames = [
        frame(
            "Release one unit",
            "Settle the entire Level 0 sphere, clear a grant at 9, then give one unit to 2.",
            "Observer 2",
            f"Credits {a}, {b}, {c}",
            "Its incoming doors read −, −, +. The one extra unit funds every ticket until collection.",
            [
                ("Paid transfers", target["observed"]["disabled"]["paidTransfers"]),
                ("First return after midpoint", "From 1, positive"),
            ],
        ),
        frame(
            "Make a copy at the midpoint",
            "On a fresh fork, 2 sets a reserved label when the second sign is negative. Its next debit carries the mark.",
            f"Observers 2 and {foreign}",
            f"2 at credit {b} · {foreign} at credit {stamp}, entry {entry}",
            "The neighbour can check the mark on an ordinary paid ticket. With the switch disabled this same ticket is clear.",
            [("Reported sign", "Negative")],
        ),
        frame(
            "Read the mark on return",
            "The original arrives from 1 on the same door in both switch settings.",
            "Observer 2",
            f"Credit {c}, entry {disabled[2]['entry']}",
            "The incoming payload reports the negative middle sign while the arrival door itself says positive.",
            [
                ("With the negative-sign switch", "Marked"),
                ("With the positive-sign switch", "Clear"),
            ],
        ),
        frame(
            "Ignore the copied sign",
            "Repeat with donors 9, 4, 25 and 12. Only the optional payload annotation changes.",
            "Observer 2 and the matched payers",
            "First three local receipts of each release",
            "The first and last doors agree once in four with either switch setting. The hypothesized sharp stationary rotation would give 5/8 after an intervening read.",
            [
                ("First adjacent repeats", "3/4"),
                ("Next adjacent repeats", "0/4"),
                ("Endpoint repeats", "1/4"),
                ("Paid transfers across four flights", "441"),
            ],
        ),
        frame(
            "Spend another unit after the debit",
            "On the donor-9 opening, 2 pays 1 immediately after the midpoint. Admit a fresh unit at 2.",
            "Observers 2, 1 and 20",
            f"2 after its debit at credit {b}; subsequent receipts {c}–{c+2}",
            "The two units meet at 20. The original can first return from 7 or 13, both negative, or go to collection. Its first return cannot be the later positive ticket.",
            [
                ("First three arrivals after the cut", "−, −, +"),
                (
                    "Original first return is positive, deferred",
                    f"{sum(cohort['deferred'])}/4",
                ),
                (
                    "Original first return is positive, early",
                    f"{sum(cohort['active'])}/4",
                ),
            ],
        ),
        frame(
            "Check whose ticket came back",
            "On the held seed 1477, use query 1 and a preparation grant at 9 or 12. Early funding produces a marked arrival from 13.",
            "Observer 2",
            "Credit 101 in both trials",
            "The complete books assign this ticket to the extra unit. The original goes to collection without returning.",
            [
                ("Marked reference receipts", "2/2"),
                ("Third receipts in the isolated controls", "0/2"),
            ],
        ),
    ]
    return dict(
        id="sequential-response",
        title="What changes when observer 2 reads the middle sign?",
        rows=["OW-03", "OW-04"],
        preparation="A whole Level 0 sphere supplies four enrolled donor histories and one isolated probe per exposure. Observer 2 reads its three successive incoming doors.",
        scope="A physically transported sign, an equal-budget disturbance, and an identity control. Material phase, equal modular intervals and a rest-energy frequency remain open.",
        frames=frames,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result = findings(rows)
    # JSON arrays carry the native ticket tuples portably.
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    deck = json.dumps(replay(result), ensure_ascii=False, indent=2) + "\n"
    replay_file = HERE / "replay.json"
    if args.record:
        replay_file.write_text(deck)
    assert deck == replay_file.read_text()
    for name, g in result["groups"].items():
        print(
            name,
            "coverage",
            g["coverage"],
            "repeats",
            g["adjacent12_adjacent23_endpoints"],
        )
    print("Original first return is +:", result["primaryOriginalReturnsPlus"])
