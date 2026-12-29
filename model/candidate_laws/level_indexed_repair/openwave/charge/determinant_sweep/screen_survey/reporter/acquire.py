"""Keep the paid guide fixed and switch on a previously selected witness's passive ink."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "based.py"))
FIXED = {1: (22, 25, 17), 2: (76, 87, 296)}


def journal(bank):
    result = []
    for entry in bank.journal(0):
        result.append(entry)
        if entry["kind"] == "credit":
            break
    return result


def books(bank):
    return [
        [int(u), bank.words(u).tobytes().hex()]
        for u in np.flatnonzero(bank.credit + bank.debit)
    ]


def difference(before, after):
    assert len(before) == len(after)
    bits = []
    for (u, x), (v, y) in zip(before, after, strict=True):
        assert u == v
        for a, b in zip(bytes.fromhex(x), bytes.fromhex(y), strict=True):
            assert b & ~32 == a
            bits.append(bool(b & 32))
    return (
        np.packbits(np.array(bits, dtype=np.uint8), bitorder="little").tobytes().hex()
    )


def acquire(level):
    with gzip.open(HERE.parent / f"based{level}.json.gz") as f:
        original = json.load(f)
    base = PRIOR["prepare"](level, stock=1)
    survey = PRIOR["Survey"](level, original["drain"])
    left, right, witness = FIXED[level]
    panels = {}
    for n, (_, r) in enumerate(survey.based()):
        if not r:
            continue
        for sense, arc in ((1, r), (-1, [0, *r[:0:-1]])):
            old = PRIOR["run_dual"](base, arc, (1, 2))
            reference = original["rows"][n]["arms"][f"{sense}/original"]
            assert books(old) == reference
            marked = PRIOR["run_dual"](base, arc, (1, 2), reporter=witness)
            assert np.array_equal(old.stock, marked.stock)
            assert np.array_equal(old.hand, marked.hand)
            row = dict(
                before=journal(old),
                after=journal(marked),
                ink=difference(reference, books(marked)),
            )
            if n in (left, right):
                controls = {}
                for tag, marks, fund, stop in (
                    ("blank", (1, 2), False, False),
                    ("no_origin_ink", (0, 0), True, False),
                    ("first_receiver_vacant", (1, 2), True, True),
                    ("zero_only", (1, 2), (1, 0), False),
                    ("one_only", (1, 2), (0, 1), False),
                ):
                    b = PRIOR["run_dual"](
                        base, arc, marks, stop=stop, reporter=witness, launch=fund
                    )
                    controls[tag] = dict(journal=journal(b), book=books(b))
                row["controls"] = controls
            panels[f"{n}/{sense}"] = row
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing records.")
    for level in (1, 2):
        data = acquire(level)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        dst = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dst.exists():
            with dst.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dst.read_bytes()) == raw
        print("Reproduced fixed reporter and controls on level", level, flush=True)
