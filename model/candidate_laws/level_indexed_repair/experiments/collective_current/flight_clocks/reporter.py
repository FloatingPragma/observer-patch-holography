"""Run two local lamps while an excess payment is held by station 7."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from switches import (
    MASK,
    advance_reserved,
    cleared,
    data,
    reserve,
    settle,
    working_books,
)

SOURCE = 8
REPORTER = 7
GATES = ("opening", "v240", "v241", "cleared")
MODES = ("mute", "positive", "swapped", "zero")


def version(bank, home):
    return int(bank.credit[home] + bank.debit[home])


def suffix(bank, home, start):
    return [int(word) for word in bank.words(home)[start:]]


def op_counts(words):
    return Counter(word & 7 for word in words)


def tag_pair(mode, payload):
    predicted, observed = (16, 8) if mode == "swapped" else (8, 16)
    return [int(bool(payload & bit)) for bit in (predicted, observed)]


def admission(bank, opening):
    return dict(
        version=version(bank, SOURCE),
        credit=int(bank.credit[SOURCE]),
        words=bytes(suffix(bank, SOURCE, version(opening, SOURCE))).hex(),
    )


def acquire(opening, reference, base, gate, mode):
    start = version(opening, REPORTER)
    counts = op_counts(opening.words(REPORTER))
    quota = op_counts(reference.words(REPORTER))
    prior = counts.copy()
    cursor = start
    credit = int(opening.credit[REPORTER])
    intake = None
    departure = None
    source_cut = None
    later_intakes = []
    bank = reserve(opening, [*base, SOURCE])
    if gate == "opening":
        source_cut = admission(opening, opening)
        advance_reserved(bank, [*base, SOURCE], limit=0)
    else:
        advance_reserved(bank, base, limit=0)
    first_bit, second_bit = (16, 8) if mode == "swapped" else (8, 16)
    while True:
        if source_cut is None:
            eligible = (
                bank.settled
                if gate == "cleared"
                else version(bank, SOURCE) >= int(gate[1:])
            )
            if eligible:
                source_cut = admission(bank, opening)
                if gate != "cleared":
                    assert source_cut["version"] == int(gate[1:])
                advance_reserved(bank, [SOURCE], limit=0)
        if bank.settled:
            assert source_cut is not None
            break
        advance_reserved(bank, limit=1)
        for word in suffix(bank, REPORTER, cursor):
            cursor += 1
            op = word & 7
            counts[op] += 1
            if op >= 3:
                credit += 1
                if intake is None and counts[op] > quota[op]:
                    peer = int(bank.priority[REPORTER, op - 3])
                    deficits = [max(0, quota[k] - counts[k]) for k in (3, 4, 5)]
                    intake = dict(
                        peer=peer,
                        slot=op - 3,
                        ordinal=counts[op],
                        entry=cursor,
                        credit=credit,
                        missingBySlot=deficits,
                    )
                    assert peer == SOURCE and counts[op] == 41
                    predicted = sum(deficits)
                    if mode != "mute" and bool(predicted) != (mode == "zero"):
                        bank.mask[REPORTER] |= first_bit
                    if mode == "zero":
                        bank.mask[REPORTER] |= second_bit
                elif intake is not None and departure is None:
                    later_intakes.append(
                        dict(
                            slot=op - 3, ordinal=counts[op], entry=cursor, credit=credit
                        )
                    )
                    if mode in ("positive", "swapped"):
                        bank.mask[REPORTER] |= second_bit
            elif intake is not None and departure is None and counts[op] > quota[op]:
                departure = dict(
                    side=op,
                    ordinal=counts[op],
                    entry=cursor,
                    credit=credit,
                    lamps=tag_pair(mode, word >> 3),
                )
                assert (op, counts[op]) == (0, 40)
        assert cursor == version(bank, REPORTER) and credit == int(
            bank.credit[REPORTER]
        )

    assert intake and departure
    ticks = departure["credit"] - intake["credit"]
    assert ticks == len(later_intakes) == sum(intake["missingBySlot"])
    signal = {
        "mute": [0, 0],
        "positive": [int(ticks > 0)] * 2,
        "swapped": [int(ticks > 0)] * 2,
        "zero": [int(ticks == 0), 1],
    }[mode]
    assert departure["lamps"] == signal
    # Match the independently received return from 7 on 8's own incoming slot.
    slot = bank.priority[SOURCE].tolist().index(REPORTER)
    ordinary_source = opening.words(SOURCE)
    return_ordinal = op_counts(ordinary_source)[3 + slot]
    return_credit = int(opening.credit[SOURCE])
    receipt = None
    for index, word in enumerate(
        suffix(bank, SOURCE, len(ordinary_source)), len(ordinary_source) + 1
    ):
        op = word & 7
        return_credit += int(op >= 3)
        if op == 3 + slot:
            return_ordinal += 1
            if return_ordinal == departure["ordinal"]:
                receipt = dict(
                    slot=slot,
                    ordinal=return_ordinal,
                    entry=index,
                    credit=return_credit,
                    lamps=tag_pair(mode, word >> 3),
                )
    assert receipt is not None and receipt["lamps"] == signal
    terminals = []
    marked_exits = []
    clean = {}
    for home in range(38):
        words = suffix(bank, home, version(opening, home))
        clean[home] = bytes(w & (255 ^ (MASK << 3)) for w in words)
        door = bank.near[home].tolist()
        if bank.a.sink not in door:
            continue
        side = door.index(bank.a.sink)
        start_ordinal = int(opening.sent[home, side])
        ref_ordinal = int(reference.sent[home, side])
        ref_credit = int(opening.credit[home])
        ordinal = start_ordinal
        for index, word in enumerate(words, version(opening, home) + 1):
            op = word & 7
            ref_credit += int(op >= 3)
            if op != side:
                continue
            ordinal += 1
            terminal = dict(
                site=home,
                side=side,
                ordinal=ordinal,
                entry=index,
                credit=ref_credit,
                lamps=tag_pair(mode, word >> 3),
            )
            terminals.append(terminal)
            if ordinal > ref_ordinal:
                marked_exits.append(terminal)
    assert len(terminals) == 4 and len(marked_exits) == 1
    assert marked_exits[0]["lamps"] == signal
    return (
        dict(
            sourceCut=source_cut,
            ordinaryIntakesBySlot=[quota[k] - prior[k] for k in (3, 4, 5)],
            arrival=intake,
            intervening=later_intakes,
            departure=departure,
            returnReceipt=receipt,
            ticks=ticks,
            terminals=terminals,
            excessExit=marked_exits[0],
        ),
        clean,
    )


def run():
    opening = cleared()
    archive = next(
        case for case in data(HERE.parent / "books.json.gz") if case["seed"] == 1901
    )
    out = []
    for name, base in (("L", [0, 0, 1]), ("R", [0, 1, 1])):
        reference = settle(opening, base)
        original = next(r for r in archive["references"] if r["base"] == base)
        reference_suffix = working_books(opening, reference)
        assert version(opening, SOURCE) == 239 and version(reference, SOURCE) == 241
        for gate in GATES:
            controls = []
            for mode in MODES:
                r, clean = acquire(opening, reference, base, gate, mode)
                if mode == "mute":
                    plain = clean
                    trial = r
                    if gate in ("opening", "cleared"):
                        scan = original["scans"][0]
                        for home, words in plain.items():
                            key = str(home)
                            if gate == "opening":
                                old = bytes.fromhex(scan["joint"].get(key, ""))
                            else:
                                old = bytes.fromhex(
                                    reference_suffix[key]["words"]
                                    + scan["serial"].get(key, "")
                                )
                            assert bytes(w & (255 ^ (MASK << 3)) for w in old) == words
                else:
                    assert clean == plain
                    for k in (
                        "sourceCut",
                        "ordinaryIntakesBySlot",
                        "arrival",
                        "intervening",
                        "ticks",
                    ):
                        assert r[k] == trial[k]
                controls.append(
                    dict(
                        mode=mode,
                        departure=r["departure"]["lamps"],
                        returnReceipt=r["returnReceipt"]["lamps"],
                        terminalLamps=[x["lamps"] for x in r["terminals"]],
                    )
                )
            out.append(
                dict(
                    background=name, grants=base, gate=gate, **trial, controls=controls
                )
            )
        readings = {t["gate"]: t for t in out if t["background"] == name}
        for key in ("sourceCut", "departure", "excessExit"):
            assert readings["v241"][key] == readings["cleared"][key]
    return dict(
        seed=1901, reporter=REPORTER, donor=SOURCE, modes=list(MODES), trials=out
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Assertions must be enabled.")
    results = run()
    path = HERE / "reporter.json"
    raw = json.dumps(results, indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    for t in results["trials"]:
        print(
            t["background"],
            t["gate"],
            t["arrival"]["credit"],
            t["departure"]["credit"],
            t["ticks"],
            t["excessExit"]["site"],
        )
