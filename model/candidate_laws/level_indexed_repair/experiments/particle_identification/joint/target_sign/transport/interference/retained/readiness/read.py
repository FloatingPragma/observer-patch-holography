"""Decode held T assays, O's science book and W's two-hop disposable receipts separately."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CAL = runpy.run_path(str(HERE.parent / "read.py"))
PI, read_books, meter, assay, signed = (
    CAL[k] for k in ("PI", "read_books", "meter", "assay", "signed")
)
T, A, B, RECEIVER, D, W, M = (
    CAL[k] for k in ("T", "A", "B", "RECEIVER", "D", "W", "M")
)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def incoming(words, roster, station):
    """Only the named observer's compact notebook and own incoming-door map."""
    slots = roster[str(station)][1]
    tape = bytes.fromhex(words.get(str(station), ""))
    assert all(3 <= w <= 5 for w in tape)
    return [slots[w - 3] for w in tape]


def receiver(spent, slots, closing, roster):
    # D's successive dated receipts, including the closing receipt, frame the entire science readout.
    arrivals = []
    for words in (spent, *slots, closing):
        arrivals.extend(incoming(words, roster, RECEIVER))
    first = arrivals.index(D)
    assert first >= 1 and all(payer == T for payer in arrivals[:first])
    frames = []
    for payer in arrivals[first:]:
        if payer == D:
            frames.append(0)
        else:
            assert payer == T and frames
            frames[-1] += 1
    assert len(frames) == 7 and frames.pop() == 0
    return first, frames


def farther(surveys, roster):
    """W compares only its seven groups of three fresh local books."""
    totals = []
    for copies in surveys:
        assert len(copies) == 3
        total = 0
        for words in copies:
            payers = incoming(words, roster, W)
            assert payers == [M] + [RECEIVER] * (len(payers) - 2) + [M]
            total += len(payers) - 2
        totals.append(total)
    assert len(totals) == 7
    return [b - a - 1 for a, b in zip(totals, totals[1:])]


def energy_sign(panel, roster, q, offsets):
    doors = assay(panel["doors"], roster, offsets)
    assert len(doors) == 85
    work = panel["price"]
    local, paid = read_books(work["words"], roster)
    n = work["free"] + 1
    assert work["cost"] == 1 and sum(paid.values()) == len(local[T]) == n
    choices = roster[str(T)][0]
    h = choices.index(local[T][0][1])
    assert local[T] == [("out", choices[(h + i) % 3], 0) for i in range(n)]
    assert doors[T] == offsets[T][h]
    return n, h, signed(q[T] * n + doors[T])


def run():
    original = load(PI / "joint/recurring_charge/books.json.gz")
    data = load(HERE / "books.json.gz")
    assert len(data) == 2
    expected = {
        f"{mode}/{s}/{k}"
        for mode in ("live", "direct")
        for s in (-1, 0, 1)
        for k in (0, 3, 6)
    } | {"no-refill"}
    cases = copies = 0
    for arm in data:
        roster = arm["roster"]
        assert set(arm["cases"]) == expected
        q, offsets = meter(roster, original["support"], original["reporters"])
        assert roster[str(T)][0] == [A, RECEIVER, B] and offsets[T] == [0, 1, 2]
        assert [q.get(site, 0) for site in (T, A, RECEIVER, B)] == [1, 0, 0, 0]
        assert W not in roster[str(T)][0] and W in roster[str(RECEIVER)][0]
        for key, row in arm["cases"].items():
            funded = key != "no-refill"
            _, sign, shift = key.split("/") if funded else ("live", 0, 3)
            sign, shift = int(sign), int(shift)
            n, first, measured = energy_sign(row["initial"], roster, q, offsets)
            assert (n, first, measured) == (5 + sign + shift, 1, sign)
            local, paid = read_books(row["spent"], roster)
            assert sum(paid.values()) == n - 1
            assert local[T] == [
                ("out", roster[str(T)][0][(1 + i) % 3], 0) for i in range(n - 1)
            ]
            shots = [energy_sign(panel, roster, q, offsets) for panel in row["cuts"]]
            assert shots == [(1, (first + n - 1) % 3, measured)] * 3
            count_before_frame, near = receiver(row["spent"], row["slots"], row["closing"], roster)
            remote = farther(row["surveys"], roster)
            assert near == remote
            assert len(near) == 6
            if funded:
                # O counts its pre-frame T receipts, then reads the slot. Score
                # the resulting absolute holding against the withheld task price.
                first_slot = 1 + near[:3].index(1)
                holding = 3 * count_before_frame + 2 - first_slot
                assert holding == n
                for first_half in (near[:3], near[3:]):
                    assert sorted(first_half) == [0, 0, 1]
                    assert signed(-(first_half.index(1) + 1)) == measured
            else:
                assert near == [0] * 6
            for words in row["slots"]:
                local, paid = read_books(words, roster)
                assert sum(paid.values()) == (7 if funded else 3)
                assert local.get(T, [])[:1] == ([("in", A, 0)] if funded else [])
                if funded:
                    assert len(local[T]) == 2 and local[T][1][0] == "out"
            read_books(row["closing"], roster)
            for survey in row["surveys"]:
                for trial in survey:
                    _, paid = read_books(trial, roster)
                    assert all(payer in (RECEIVER, M) for payer, _, _ in paid)
                    assert all(paid.get((M, v, 0), 0) == 2 for v in roster[str(M)][0])
                    copies += 1
            cases += 1
    assert (cases, copies) == (38, 798)
    print(
        "Signs -1, 0, +1 gave slots 1, 3, 2 on both turns in all 36 replenished histories."
    )
    print(
        "Both observers agreed, including all +3/+6 stock shifts and direct substitutes. Both blanks were silent in all six slots."
    )
    print(
        "38 histories, 152 independent 85-reporter and local work cuts, 798 framed two-hop survey copies."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
