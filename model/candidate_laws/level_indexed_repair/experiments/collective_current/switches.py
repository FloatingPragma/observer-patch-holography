"""Carry independent early and late choices on the two seed-1901 four-unit histories."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "four_body_field")]
from books import advance_reserved, prepare_witness, reserve, settle, working_books
from engine import prepare, Settlement
from read import data, unpack, book_order, check_one

SOURCE = 8
FIRST_DEBIT = 240
MASK = 24


def cleared():
    ordinary, witness = prepare_witness(1901)
    opening = prepare(level=0, stock=4, placement=1, seed=1901)
    clear = Settlement(
        replace(opening, mask=opening.mask & np.uint8(255 ^ MASK))
    ).advance()
    clear = settle(clear, dict(enumerate(witness["phase"])))
    clear = reserve(clear, [0] * 16)
    for tick in witness["clockIncrements"]:
        prior = int(clear.credit[0])
        advance_reserved(clear, [0])
        assert int(clear.credit[0]) - prior == tick
    for u in np.flatnonzero(opening.active):
        assert np.array_equal(clear.words(u), ordinary.words(u) & (255 ^ (MASK << 3)))
    assert not (clear.mask & MASK).any() and clear.settled
    return clear


def acquire():
    case = data(HERE / "books.json.gz")[1]
    opening = cleared()
    out = []
    for ref in case["references"][1:]:
        (r,) = ref["scans"]
        full = ref["base"] + [r["source"]]
        assert full[-1] == SOURCE
        source = check_one(case, ref, r, True)
        joint = unpack(case["opening"], r["joint"])
        _, stamps = book_order(joint, case["sink"])
        for early, late in [(8, 16), (16, 8)]:
            for A, B in product((0, 1), repeat=2):
                z = reserve(opening, full)
                advance_reserved(z, full, limit=0)
                if A:
                    z.mask[SOURCE] |= early
                while int(z.credit[SOURCE] + z.debit[SOURCE]) < FIRST_DEBIT:
                    assert not z.settled
                    advance_reserved(z, limit=1)
                assert int(z.credit[SOURCE] + z.debit[SOURCE]) == FIRST_DEBIT
                assert int(z.credit[SOURCE]) == 118 and int(z.stock[SOURCE]) == 1
                if B:
                    z.mask[SOURCE] |= late
                advance_reserved(z)
                assert z.settled
                books = working_books(opening, z)
                for u, bank in books.items():
                    original = joint[u]
                    assert dict(bank, words="") == dict(original, words="")
                    assert bytes(
                        w & (255 ^ (MASK << 3)) for w in bytes.fromhex(bank["words"])
                    ) == bytes(
                        w & (255 ^ (MASK << 3))
                        for w in bytes.fromhex(original["words"])
                    )

                def payload(event):
                    u, entry, _ = stamps[event]
                    return int(z.words(u)[entry - 1]) >> 3

                for name in ("actualFundingPath", "causalCurrent"):
                    path = source[name]
                    for i, (u, side, ordinal) in enumerate(path):
                        issue = (u, side, ordinal, 0)
                        if name == "causalCurrent":
                            assert bool(payload(issue) & late) == bool(B)
                        if name == "actualFundingPath":
                            assert bool(payload(issue) & early) == bool(A)
                        if i < len(path) - 1:
                            assert payload(issue) == payload((u, side, ordinal, 1))
                wave = tuple(source["additionalExit"][:3]) + (0,)
                body = tuple(source["physicalExit"][:3]) + (0,)
                assert bool(payload(body) & late) is False
                assert (
                    int(bool(payload(body) & early)),
                    int(bool(payload(wave) & late)),
                ) == (A, B)
                out.append(
                    dict(
                        plan=full,
                        earlyBit=early,
                        lateBit=late,
                        choices=[A, B],
                        openingSourceCredit=int(opening.credit[SOURCE]),
                        sourceCut=dict(entry=FIRST_DEBIT, credit=118, spendable=0),
                        body=source["physicalExit"],
                        bodyPayload=payload(body),
                        wave=source["additionalExit"],
                        wavePayload=payload(wave),
                        words={u: b["words"] for u, b in books.items() if b["words"]},
                    )
                )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    rows = acquire()
    path = HERE / "switches.json.gz"
    raw = json.dumps(rows, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(rows), "verified native switch arms")
