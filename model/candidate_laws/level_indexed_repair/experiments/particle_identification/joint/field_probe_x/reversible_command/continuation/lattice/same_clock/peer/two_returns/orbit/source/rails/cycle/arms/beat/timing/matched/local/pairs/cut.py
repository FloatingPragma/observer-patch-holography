"""Repeat with H at the predicted cost of its 450th purchase and one less."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIRS = run_path(str(HERE / "acquire.py"))
BASE, A = PAIRS["BASE"], PAIRS["A"]
P, H, C1, M, C3, R = 0, 1, 6, 7, 10, 11


def trial(app, ids, script, rev):
    b = A["Settlement"](app)
    BASE["M"]["Lab"](b, dict(enumerate(ids))).command([ids[u] for u in script])
    meters = []
    for j in (10, 450):
        while b.debit[ids[P]] < 3 * j:
            assert not b.settled
            b.advance(limit=1, reverse=rev)
        assert b.debit[ids[P]] == 3 * j
        meters.append(BASE["work"](b, ids, H))
    b.advance(reverse=rev)
    assert b.settled and (b.stock[ids] == 1).all()
    words = [b.words(i).tobytes().hex() for i in ids]
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, app.bea))]
    return words, marks, meters


def panel(lab):
    app, ids = PAIRS["opening"](lab)
    out = {}
    for n in (534, 533):
        stock = app.stock.copy()
        stock[ids[H]] = 1 + n
        for code in ("00", "01", "10", "11"):
            script = ([M, C3] if code[0] == "1" else []) + (
                [C1, R] if code[1] == "1" else []
            )
            row = {}
            for peer in (H, M):
                opened = replace(app, stock=stock, bea=ids[peer])
                result = trial(opened, ids, script, False)
                assert result == trial(opened, ids, script, True)
                words, marks, meters = result
                assert row.setdefault("words", words) == words
                assert row.setdefault("tests", meters) == meters
                row[str(peer)] = marks
            out[f"{n}/{code}"] = row
    print(lab["level"], lab["reverse_priority"], flush=True)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    root = HERE.parents[3]
    raw = decompress((root / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(root / "check.py"))["HASH"]
    trials = [
        panel(lab) for lab in json.loads(raw) if lab["side"] == lab["extension"] == 2
    ]
    raw = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "cut.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
