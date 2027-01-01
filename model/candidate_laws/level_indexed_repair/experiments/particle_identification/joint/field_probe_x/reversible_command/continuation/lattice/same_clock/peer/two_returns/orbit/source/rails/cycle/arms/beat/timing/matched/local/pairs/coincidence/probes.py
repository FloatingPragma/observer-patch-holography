"""Keep the same source and compare five-payment instructions."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
PROBES = {"Y": (6, 7, 6, 6, 10), "E": (6, 7, 6, 8, 9), "N": (8, 9, 8, 8, 15)}


def release(app, ids, pairs, script, reverse, measure):
    b = A["ARM"]["Settlement"](app)
    lab = A["BASE"]["M"]["Lab"](b, dict(enumerate(ids)))
    lab.command([ids[i] for pair in pairs for i in pair])
    assert (b.stock == app.stock).all()
    lab.command([ids[i] for i in script])
    assert b.credit[0] == 0 and b.credit[ids[1]] == 1 and b.debit[ids[1]] == 0
    assert (b.credit.sum(), b.debit.sum()) == (9, 9)
    tests = []
    if measure:
        for j in (1, 2, 3):
            while b.debit[0] < 3 * j:
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            assert b.debit[0] == 3 * j
            tests.append(A["BASE"]["work"](b, ids, 1))
    b.advance(reverse=reverse)
    assert b.settled and (b.stock[ids] == 1).all()
    words = [b.words(i).tobytes().hex() for i in ids]
    stamps = [b.front[k, : b.credit[u]].tolist() for k, u in enumerate((0, app.bea))]
    return words, stamps, tests


def run(level, rev, fuel, probes=PROBES):
    app, ids = A["opening"](level, rev, fuel)
    out = {}
    for x, y, key in product("01", "01", probes):
        ops = A["operations"](x + y + "00")
        row = out[x + y + key] = {}
        for i, v in enumerate(ids):
            if v % 2 == 0:
                continue
            opened = replace(app, bea=v)
            data = release(opened, ids, ops, probes[key], False, i == 1)
            assert data == release(opened, ids, ops[::-1], probes[key], True, i == 1)
            words, stamps, tests = data
            assert row.setdefault("words", words) == words
            row[str(i)] = stamps
            if tests:
                row["work"] = tests
    print(level, rev, fuel, flush=True)
    return out


def archive(commands, name):
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    cases = [run(*p, commands) for p in product((2, 202), (False, True), (32, 1024))]
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / name
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    archive(PROBES, "probes.json.gz")
