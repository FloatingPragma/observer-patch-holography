"""Record the two clock payers and the phase payer on unchanged single-orbit releases."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE.parent / "acquire.py"))
LAB = SRC["LABFILE"]


def campaign(level, desc, reverse):
    disc, xy, offset = LAB["LAB"]["chart"](level, 0)
    orbit, layout = LAB["layout"](level, 0)
    gate = layout[orbit[0]][0]
    neighbours = LAB["LAB"]["discs"]["near"](gate)
    homes = sorted({gate, *neighbours})
    table = LAB["TABLE"]
    out = {}
    for name, phases in LAB["ARMS"].items():
        b, coords, _ = SRC["PROBE"]["prepare"](
            SRC["TEMPLATE"], (level, 0, desc, 0), reverse, changes=(),
            hands=tuple(tuple(h for h, _ in line) for line in table),
            counts=tuple(n for _, n in table[0]),
        )
        early = []
        for phase in phases:
            for j in (-2, -1):
                slot = (phase + j) % 8
                msg = SRC["PAY"](b, coords[LAB["ORBIT"][slot]])
                assert msg and list(map(int, msg[:2])) == [orbit[slot], orbit[(slot+1)%8]]
                early.append(msg)
        cut = b.credit + b.debit
        b.advance(reverse=reverse)
        assert b.settled
        tape = {}
        for u in homes:
            i = coords[xy[u]]
            tape[str(disc.sparse(u))] = b.words(i)[cut[i]:].tobytes().hex()
        out[name] = dict(early=early, books=tape, total=int(b.sent.sum()))
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    result = {}
    for level, desc, reverse in product((5, 202), (0, 1), (0, 1)):
        result[f"{level}/0/{desc}/{reverse}"] = campaign(level, desc, reverse)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both payers and the phase neighbour recorded on all 32 original exposures.")
