"""Repeated single grants on C and a fresh comparison at D."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def run(a, ids, pulses, reverse):
    budget = Counter(ids[i] for i in pulses)
    b = A["reserve"](A["Settlement"](a), budget)
    for j, index in enumerate(pulses, 1):
        b.advance(limit=128, reverse=reverse)
        for u, v in [
            (ids[0], ids[1]),
            (ids[1], ids[0]),
            (ids[6], ids[1]),
            (ids[8], ids[1]),
        ]:
            k = 3 + list(a.priority[u]).index(v)
            assert b.words(u).tolist().count(k) == 64 * j
        assert b.debit[ids[1]] == 192 * j
        A["advance_reserved"](b, {ids[index]: 1}, limit=0)
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    assert all(b.stock[v] == 1 for v in ids)
    assert b.stock[a.sink] == int(a.stock[ids].sum()) - 10 + len(pulses)
    return dict(
        stock=a.stock[ids].tolist(),
        pulses=pulses,
        words=[b.words(v).tobytes().hex() for v in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate(ids[:2])],
    )


def measure(level, side):
    a, ids = A["setup"](level, side, False, False)
    rows = {}
    for d in range(-3, 5):
        stock = a.stock.copy()
        stock[ids[6 if d >= 0 else 8]] += abs(d)
        app = replace(a, stock=stock)
        if 1 <= abs(d) <= 3:
            quiet = A["run"](app, ids, "", False)
            assert quiet == A["run"](app, ids, "", True)
            rows[f"quiet{d}"] = dict(stock=stock[ids].tolist(), pulses=[], **quiet)
        for test, pulses in (("near", [6] * 8), ("outer", [6, 9])):
            obs = run(app, ids, pulses, False)
            assert obs == run(app, ids, pulses, True)
            rows[f"{test}{d}"] = obs
    print(level, side, len(rows), flush=True)
    return dict(level=level, side=side, ids=ids, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record writes a new archive.")
    tests = [measure(level, side) for level in (2, 202) for side in (1, 2)]
    raw = json.dumps(tests, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    out = HERE / "one_unit.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
