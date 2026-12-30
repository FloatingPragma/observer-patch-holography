"""Regression tests for the free returns, clock swap and paid relay controls."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).parent / "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/return_clock/ordinary"
DATES = run_path(str(HERE / "dates.py"))
PAIR = DATES["PAIR"]
DELAY = run_path(str(HERE / "delay.py"))


def test_flights_and_minimum_visit_flags():
    PAIR["SIGNAL"]["LAB"]["check"]()
    assert len(PAIR["SIGNAL"]["check"]()) == 26


def test_swapped_instruments_and_compatible_dates():
    DATES["check"]()


def test_delay_including_zero_and_late_label_controls():
    assert sum(DELAY["check"]().values()) == 321


def test_first_payer_is_needed_at_fixed_local_reading():
    raw = PAIR["PRE"]["load"](HERE / "paired.json.gz")
    roster = PAIR["PRE"]["setup"]("202/2026", 3, 96)[1]
    a, b = raw["77"], raw["114/135"]
    for name in ("1", "11"):
        def prefix(row):
            tape = bytes.fromhex(row[name]["words"]["2"])
            end = next(i for i, t in enumerate(tape) if t % 8 == 4)
            return tape[:end+1], row[name]["answer"]
        assert prefix(a) == prefix(b)
    assert PAIR["payer"]([*a["prep"], a["free"]], roster) == 110
    assert PAIR["payer"]([*b["prep"], b["free"]], roster) == 114
    assert PAIR["decode"](a["answer"]) == (31, ((10, (71, 17)),))


def test_a_fast_mark_moved_across_the_return_invalidates_the_date():
    row = PAIR["PRE"]["load"](HERE / "paired.json.gz")["77"]["1"]
    tape = bytearray.fromhex(row["words"]["2"])
    pos = next(i for i, x in enumerate(tape) if x % 8 == 4)
    assert tape[pos-1] == 3
    date = (3, Fraction(1, 2), Fraction(47, 4), Fraction(201, 4))
    DATES["verify_order"](tape.hex(), *date)
    tape[pos-1], tape[pos] = tape[pos], tape[pos-1]
    with pytest.raises(AssertionError):
        DATES["verify_order"](tape.hex(), *date)


def test_same_doors_and_counts_different_payload():
    row = PAIR["PRE"]["load"](HERE / "delay.json.gz")["77"]["7"]
    tape = bytearray.fromhex(row["words"]["35"])
    assert DELAY["delay"](35, tape.hex()) == 7
    i = next(i for i, op in enumerate(tape) if op % 16 == 12)
    tape[i] ^= 8
    assert DELAY["delay"](35, tape.hex()) == 6
    changed = row["words"] | {"35": tape.hex()}
    roster = PAIR["PRE"]["setup"]("202/2026", 3, 96)[1]
    with pytest.raises(AssertionError):
        DELAY["LAB"]["remove"](changed, roster, row["turns"])


def test_changing_a_credit_is_detected_even_at_fixed_mask():
    trial = PAIR["PRE"]["load"](HERE / "paired.json.gz")["77"]
    _, roster, sink, _, _ = PAIR["PRE"]["setup"]("202/2026", 3, 96)
    source, _ = PAIR["PLAN"]["passages"]()
    for arm in (trial, trial["1"], trial["11"]):
        arm["answer"][1][5] += 1 << 32
    with pytest.raises(AssertionError):
        PAIR["compare"](trial, (77,), roster, sink, PAIR["PLAN"]["receipts"](source))
