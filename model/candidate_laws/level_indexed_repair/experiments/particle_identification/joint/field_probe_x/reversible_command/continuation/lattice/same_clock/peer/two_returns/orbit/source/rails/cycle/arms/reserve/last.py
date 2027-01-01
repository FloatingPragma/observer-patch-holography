"""Move only H's incoming priority at P. Acquire both outer registrations."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "register.py"))
R, A = N["R"], N["A"]


def panel(lab, rows):
    a, ids = A["setup"](lab["level"], lab["side"], False, False)
    assert ids == lab["ids"]
    order = a.priority.copy()
    p, h = ids[:2]
    assert order[p].tolist()[-1] != h
    order[p] = [v for v in order[p] if v != h] + [h]
    data = {}
    for row in rows:
        if row["q"] != 342 or row["selector"] == "none":
            continue
        stock = a.stock.copy()
        stock[ids] = row["stock"]
        records = []
        word = None
        for key in (1, 7, 9):
            app = replace(a, stock=stock, priority=order, bea=ids[key])
            changed = N["registered"](app, ids, False)
            assert changed == N["registered"](app, ids, True)
            assert changed["words"][1:] == row["words"][1:]
            if records:
                assert changed["words"][0] == word
            word = changed["words"][0]
            records.append(changed["front"])
        data[row["selector"] + str(row["d"])] = [word, records]
    print(lab["level"], lab["side"], len(data), flush=True)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes only a new archive.")
    samples = [panel(lab, rows) for lab, rows in R["panels"]("books")]
    raw = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    out = HERE / "last.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
