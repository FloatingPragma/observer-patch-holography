"""Date the two arrivals by blank payments from the third neighbour."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
NATIVE = BASE["LAB"]["NATIVE"]
GATE, R, TURNS = 32676969, 32676866, 8


def timed(bank, ids, grants):
    gate, r = ids[GATE], ids[R]
    taps = list(map(int, bank.near[r]))
    assert set(taps) == {ids[u] for u in (32676889, 32676871, 32670725)}
    for u in grants:
        bank.stock[ids[u]] += 1
    total = int(bank.stock.sum())
    view = NATIVE["View"](*(getattr(bank, k).ctypes.data for k in NATIVE["FIELDS"]))
    advance = NATIVE["native"]().advance

    def half():
        if bank.settled or advance(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                   bank.front.shape[1], 0, 1):
            raise RuntimeError("The launch stopped before the clock completed")

    assert not bank.credit[gate]
    while not bank.credit[gate]:
        half()
    assert bank.stock[r] == 1 and not bank.credit[r] and not bank.debit[r]
    bank.stock[r] += 3 * TURNS
    # Collect each motor payment at its own recipient after the complete
    # intake. No science receipt is suppressed, even on a shared intake.
    for turn in range(TURNS):
        prior = {i: int(bank.credit[i] + bank.debit[i]) for i in taps}
        while bank.debit[r] == 3 * turn:
            half()
        assert bank.debit[r] == 3 * (turn + 1)
        assert sorted(bank.words(r)[-3:].tolist()) == [0, 1, 2]
        for i in taps:
            word = 3 + bank.priority[i].tolist().index(r)
            assert bank.words(i)[prior[i]:].tolist().count(word) == 1
            assert bank.stock[i] >= 1
            bank.stock[i] -= 1
        assert int(bank.stock.sum()) == total + 3 * (TURNS - turn - 1)
    BASE["LAB"]["service"](bank, ids, [])
    assert int(bank.stock.sum()) == total


def campaign(width, sense):
    records = {}
    for source in BASE["BOARD"]["SOURCES"]:
        opening = BASE["prepare"](width, sense, source)
        records[str(source)] = BASE["shot"](opening, 3, 12, launch=timed)
        if source == 1:
            late = (*opening[:-1], BASE["DELAY"])
            records["late"] = BASE["shot"](late, 3, 12, launch=timed)
            records["late_off"] = BASE["shot"](late, 3, 12)
    other = BASE["prepare"](width, sense, 2, separate=True)
    records["separate"] = BASE["shot"](other, 3, 12, launch=timed)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    records = {}
    for sense in (-1, 1):
        row = campaign(7, sense)
        assert row == campaign(8, sense)
        records[str(sense)] = row
        print("Widths seven and eight", sense, flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "clock.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
