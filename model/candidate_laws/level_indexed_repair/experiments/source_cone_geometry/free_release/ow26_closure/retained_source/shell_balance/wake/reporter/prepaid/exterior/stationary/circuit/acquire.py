"""Follow one passive bit from a named local cut through ordinary paid transfers."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
EXTERIOR = HERE.parents[1]
LAB = run_path(str(EXTERIOR / "check.py"))["LAB"]["LAB"]
BIT = 16
TRIGGERS = {16: (0, 3, 4, 6), 113: (0, 1, 2), 23: (0, 3, 4, 6, 7)}


def fresh_words(opening, end, mesh):
    start = opening.credit + opening.debit
    changed = np.flatnonzero(end.credit + end.debit != start)
    return {
        str(2 * mesh.names[i // 2] + int(i % 2)): end.words(i)[start[i]:].tobytes()
        for i in changed
    }


def marked_shot(opening, grants, site, cut):
    """Place the bit once, at the first native pause that matches this local cut."""
    from continuation import reserve, advance_reserved

    bank = reserve(opening, grants)
    assert not np.any(bank.mask & BIT)
    advance_reserved(bank, grants, limit=0)
    prior = int(opening.debit[site] + opening.credit[site])
    placed = False
    while True:
        local_count = int(bank.debit[site] + bank.credit[site]) - prior
        if local_count == cut and not placed:
            bank.mask[site] |= BIT
            placed = True
        if bank.settled:
            break
        bank.advance(limit=1)
    return bank, placed


def test_arm(rig, opening, grants, archived):
    from continuation import reserve, advance_reserved

    loc, mesh = rig["loc"], rig["mesh"]
    plain = reserve(opening, grants)
    advance_reserved(plain, grants)
    reference = fresh_words(opening, plain, mesh)
    assert plain.settled and plain.stock[mesh.sink] == opening.stock[mesh.sink]
    assert reference == {
        home: bytes(value & ~(BIT << 3) for value in bytes.fromhex(words))
        for home, words in archived.items()
    }
    shots = {}
    for home, cuts in TRIGGERS.items():
        for cut in cuts:
            bank, placed = marked_shot(opening, grants, loc(home), cut)
            for field in ("stock", "sent", "hand", "credit", "debit"):
                np.testing.assert_array_equal(getattr(bank, field), getattr(plain, field))
            result = fresh_words(opening, bank, mesh)
            assert result.keys() == reference.keys()
            marked = {}
            for name, words in result.items():
                assert bytes(value & ~(BIT << 3) for value in words) == reference[name]
                indices = [j for j, value in enumerate(words, 1) if value & (BIT << 3)]
                if indices:
                    marked[name] = indices
            assert placed or not marked
            shots[f"{home}/{cut}"] = dict(placed=placed, marked=marked)
    return shots


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from engine import Settlement

    loc = rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, turn in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + turn) % 3
    base = Settlement(replace(base.a, stock=base.stock.copy(), hand=hand,
                              mask=base.mask.copy())).advance()
    exterior = json.loads(gzip.decompress((EXTERIOR / "books.json.gz").read_bytes()))
    prefix = json.loads(gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes()))
    b_donor, c_donor = exterior["donors"]
    form = LAB["instrument"](rig, {}, set())
    science = [loc(16)] * 6
    rows = {}
    for name, donor, dose in (("B3", b_donor, 3), ("B0", b_donor, 0), ("C3", c_donor, 3)):
        opened, source_words = form(base, donor, dose, {})
        assert source_words == prefix["rows"][str(donor)]["budgets"][str(dose)]["shots"]["plain"]
        expected = exterior["rows"][str(donor)]["trials"][str(dose)]["plain"]["words"]
        rows[name] = test_arm(rig, opened, science, expected)
    both = [loc(b_donor)] * 3 + science
    rows["jointB"] = test_arm(rig, base, both, exterior["rows"][str(b_donor)]["joint"])
    return rows


def check_circuit(rows):
    def entries(source, cut, receiver, arm="B3"):
        shot = rows[arm][f"{source}/{cut}"]
        assert shot["placed"]
        return shot["marked"].get(str(receiver), [])

    # Check the whole prefix at the far end, including possible earlier arrivals.
    assert entries(16, 3, 113) == [2, 3]
    assert entries(113, 1, 16) == [8, 9]
    assert entries(16, 6, 23) == []
    assert entries(23, 7, 16) == []
    # The native visit can issue two tickets or write two incoming receipts.
    assert not rows["B3"]["16/4"]["placed"] and not rows["B3"]["23/3"]["placed"]
    # Earlier positives and the eligible cut after the two receipts at 23.
    assert entries(16, 0, 113) == [1, 2, 3]
    assert entries(16, 3, 23) == [3, 5, 6, 7, 8]
    assert entries(23, 4, 16)[0] == 6
    assert entries(16, 6, 113) == [2, 3]
    assert entries(113, 2, 16) == [8, 9]
    assert entries(23, 6, 20) == entries(23, 7, 20) == [3, 4]
    for arm in ("B0", "C3", "jointB"):
        assert entries(16, 6, 113, arm) == [2, 3]
        assert entries(16, 6, 23, arm) == []
        assert entries(113, 1, 16, arm) == [8, 9]
    assert all(not rows[arm]["23/7"]["placed"] for arm in ("B0", "C3"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    readings = acquire(14)
    assert acquire(18) == readings
    check_circuit(readings)
    raw = json.dumps(readings, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "marks.json.gz"
    if opts.record:
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(path)
    assert gzip.decompress(path.read_bytes()) == raw
    print("B3: a bit at 16 after entry 3 first reaches 113 at entry 2;"
          " a bit at 113 after entry 1 first reaches 16 at entry 8.")
    print("A bit at 16 after entry 6 never reaches 23;"
          " a bit at 23 after entry 7 reaches 20 at entry 3 and never reaches 16.")
