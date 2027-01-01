"""Read marks returned along the two long paths on the same releases."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A = run_path(str(HERE.parent / "acquire.py"))


def registered(app, ids, reverse):
    bank = A["Settlement"](app)
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(
        words=[bank.words(u).tobytes().hex() for u in ids],
        front=[
            bank.front[i, : bank.credit[u]].tolist() for i, u in enumerate((0, app.bea))
        ],
    )


def panel(lab, rows):
    a, ids = A["setup"](lab["level"], lab["side"], False, False)
    assert ids == lab["ids"]
    result = {}
    for row in rows:
        if row["q"] != 342 or row["selector"] == "none":
            continue
        stock = a.stock.copy()
        stock[ids] = row["stock"]
        items = []
        for idx in (7, 9):
            app = replace(a, stock=stock, bea=ids[idx])
            pair = registered(app, ids, False)
            assert pair == registered(app, ids, True)
            assert pair["words"] == row["words"]
            items.append(pair["front"])
        result[row["selector"] + str(row["d"])] = items
    print(lab["level"], lab["side"], len(result), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record writes only a new archive.")
    samples = [panel(lab, rows) for lab, rows in R["panels"]("books")]
    raw = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    out = HERE / "echoes.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
