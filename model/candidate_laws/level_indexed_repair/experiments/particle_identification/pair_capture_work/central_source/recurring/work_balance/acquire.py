"""Price the correction for 512 individually cleared releases from the same donor."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
LAB, C, V, DONOR = BASE["LAB"], 389, 390, 153
CUTS = (1, 8, 32, 128, 512)
funding, reserve, mobile = (BASE[k] for k in ("funding", "reserve", "mobile"))
mark, words = LAB["mark"], LAB["words"]


def openings():
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "1478"
    ]
    op = LAB["prepare"](2, stock=1, seed=1478)
    homes = list(map(int, np.flatnonzero(op.active[: op.sink])))
    near = list(map(int, op.near[C]))
    inv = op.stock.copy()
    inv[[83, *near]] = 0
    cold = LAB["Settlement"](
        replace(op, stock=inv, mask=np.zeros_like(op.mask))
    ).advance()
    survey = BASE["calibrate"](cold, homes)
    assert survey == archive["survey"]
    start = bytes.fromhex(survey["ballots"])[homes.index(C)]
    base, setup = BASE["switch"](cold, 1, near[start:] + near[:start])
    assert setup == archive["1"]["setup"]
    for j, donor in enumerate((148, 153)):
        assert mobile(base, donor) == archive["1"]["science"][j]
    banks = {}
    for name in ("bypass", "issue"):
        b = reserve(base, {DONOR: CUTS[-1], C: 2, V: 2})
        old = archive["late"][name]
        begin = mark(b)
        assert funding(b, C if name == "issue" else V) == old["funded"]
        if name == "issue":
            assert BASE["attempt"](b, C)
        assert words(b, begin) == old["local"]
        begin = mark(b)
        b.advance()
        assert b.settled and words(b, begin) == old["clearance"]
        assert (b.stock[homes] == 1).all()
        banks[name] = b
    assert np.flatnonzero(banks["issue"].hand != banks["bypass"].hand).tolist() == [C]
    return banks, homes


def count_words(bank, start, homes):
    bins = []
    for u in homes:
        events = bank.words(u)[start[u] :]
        seen = np.bincount(events, minlength=6)
        assert len(seen) == 6
        bins.append(list(map(int, seen)))
    return bins


def acquire():
    banks, homes = openings()
    out = {"homes": homes, "bypass": {}, "issue": {}}
    for name, bank in banks.items():
        previous = 0
        for dose in CUTS:
            start = mark(bank)
            dates = []
            for _ in range(previous, dose):
                dates.append(funding(bank, DONOR)[1])
                bank.advance()
                assert bank.settled
            counts = count_words(bank, start, homes)
            assert (bank.stock[homes] == 1).all()
            c = C if name == "bypass" else V
            corrected = reserve(bank, [c, 148])
            correction = mobile(corrected, c)
            assert (corrected.stock[homes] == 1).all()
            held = mobile(corrected, 148)
            out[name][dose] = dict(
                dates=dates, counts=counts, correction=correction, held=held
            )
            previous = dose
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "All 1,024 free flights, ten corrective flights and ten held probes reproduced."
    )
