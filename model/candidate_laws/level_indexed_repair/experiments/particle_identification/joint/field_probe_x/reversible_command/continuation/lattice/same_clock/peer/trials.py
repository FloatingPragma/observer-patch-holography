"""Recover the original commands and make an arbitrary subset of local swaps."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "batch.py"))
N, W, P, Z = B["LAB"]["CREW"]
R, LAB = B["R"], B["LAB"]
WINDOWS = B["REPEATED"] + (1472, 1704, 1764, 1832)
SETS = {
    "records": {"base": (), "changed": (69,)},
    "later": {
        "base": (),
        "one": (129,),
        "odd": WINDOWS[::2],
        "even": WINDOWS[1::2],
        "all": WINDOWS,
    },
}


def tours(label):
    lab = LAB["read"]("books.json.gz")[label]
    decoder = R["table"]()
    _, more, _ = R["TEST"]["local_reader"]()
    for name, _, digest in B["TRIALS"]:
        raw = decompress((HERE.parent / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        data = json.loads(raw)
        row = data[label]
        answers = tuple(R["decode"](bytes.fromhex(row["words"][str(N)]), decoder))
        tickets = []
        full = R["audit"](lab, row, data["pairs"], answers, more, ledger=tickets)
        assert tuple(
            i
            for i, (s, d, e, *_) in enumerate(full, 1)
            if s == (2, 0, 2, 0) and d + e == "WP"
        ) == ((69,) if name == "records" else WINDOWS)
        yield name, lab, dict(row, tickets=tickets), answers


def change(tickets, windows):
    edits = []
    for w in windows:
        tickets, j, _, credit = B["change"](tickets, w)
        assert credit == 14 * w - 4
        edits.append(j)
    return tickets, set(edits)
