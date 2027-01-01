"""Measure a standard purchase on disposable copies at P's bench."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE.parent / "purchase" / "acquire.py"))
A = BENCH["A"]
READER = run_path(str(HERE / "read.py"))
SWAP = (1, 0, 6, 7, 8, 9, 2, 3, 4, 5)


def prices(lab, orig, ids, r, reverse):
    app = replace(orig, stock=orig.stock.copy())
    app.stock[ids] = r["stock"]
    budget = Counter()
    for row in r["actions"][:2]:
        budget.update(dict(zip(ids[2:], row, strict=True)))
    b = A["reserve"](A["Settlement"](app), budget)
    for row, steps in zip(r["actions"][:2], (64, 32), strict=True):
        b.advance(limit=2 * steps, reverse=reverse)
        A["advance_reserved"](b, dict(zip(ids[2:], row, strict=True)), limit=0)
    results = []
    for j in range(112, 120):
        b.advance(limit=32 if j == 112 else 2, reverse=reverse)
        for i, u in enumerate(ids):
            assert r["words"][i].startswith(b.words(u).tobytes().hex())
            if i < 2:
                assert b.debit[u] == 3 * j
                assert (
                    r["front"][i][: b.credit[u]] == b.front[i, : b.credit[u]].tolist()
                )
        swapped = [ids[i] for i in SWAP]
        results.append(
            {mode: BENCH["price"](b, swapped, mode) for mode in ("", "outer", "near")}
        )
    return results


def collect():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    out = []
    for lab in json.loads(raw):
        if lab["priority_reversed"]:
            continue
        a, ids = A["setup"](lab["level"], lab["side"], False, False)
        assert ids == lab["ids"]
        part = {}
        for name, row in lab["rows"].items():
            sample = prices(lab, a, ids, row, False)
            assert sample == prices(lab, a, ids, row, True)
            part[name] = sample
        print(lab["level"], lab["side"], len(part), flush=True)
        out.append(part)
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    p = HERE / "prices.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(p.read_bytes()) == raw
    print(sha256(raw).hexdigest())
