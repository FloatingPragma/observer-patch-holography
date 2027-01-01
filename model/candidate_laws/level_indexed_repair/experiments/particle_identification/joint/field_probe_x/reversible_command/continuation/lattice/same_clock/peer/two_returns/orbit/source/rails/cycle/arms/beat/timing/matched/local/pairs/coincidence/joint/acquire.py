"""Use actual mounted payments, then ordinary release to settlement."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
Settlement = A["ARM"]["Settlement"]
Lab = A["BASE"]["M"]["Lab"]


def trial(app, ids, xy, flags, reverse):
    assert ids[:2] == [0, app.bea]
    b = Settlement(app)
    device = Lab(b, dict(enumerate(ids)))
    pairs = A["operations"](xy + "00")
    if reverse:
        pairs.reverse()
    device.command([ids[i] for pair in pairs for i in pair])
    assert (b.stock == app.stock).all()
    device.command([ids[i] for i in (6, 7, 6, 8, 9)])  # E
    # Always process payers in intake order. Their recipients are all on
    # the other lane. Each batch ends before the next one is authorized.
    for number, held in enumerate((None, 11, 10, 10), 1):
        skip = held if number > 1 and flags[number - 2] == "1" else None
        for parity in (0, 1):
            batch = []
            for i in sorted(
                range(20), key=ids.__getitem__, reverse=bool(app_rev(app, ids))
            ):
                u = ids[i]
                if i != skip and u % 2 == parity:
                    batch.extend([u] * min(3, int(b.stock[u]) - 1))
            device.command(batch)
        assert b.debit[app.bea] == 3 * number
    b.advance(reverse=reverse)
    assert b.settled and (b.stock[ids] == 1).all()
    return {
        "words": [b.words(i).tobytes().hex() for i in ids],
        "1": [b.front[k, : b.credit[u]].tolist() for k, u in enumerate(ids[:2])],
    }


def app_rev(app, ids):
    return app.priority[ids[0], 0] > app.priority[ids[0], 1]


def panel(level, reverse_priority, fuel):
    app, ids = A["opening"](level, reverse_priority, fuel)
    assert bool(app_rev(app, ids)) == reverse_priority
    answers = {}
    for key in product("01", repeat=5):
        xy, flags = "".join(key[:2]), "".join(key[2:])
        row = trial(app, ids, xy, flags, False)
        assert row == trial(app, ids, xy, flags, True)
        answers[xy + flags] = row
    print(level, reverse_priority, fuel, flush=True)
    return answers


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = [panel(*p) for p in product((2, 202), (False, True), (32, 1024))]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest())
