"""Price H's job on copies of free Q=342 releases after exchanges 213 to 220."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "purchase" / "acquire.py"))
A = M["A"]


def trial(a, ids, row, reverse):
    stock = a.stock.copy()
    stock[ids] = row["stock"]
    bank = A["Settlement"](replace(a, stock=stock))
    last = 0
    tests = []
    for j in range(213, 221):
        bank.advance(limit=2 * (j - last), reverse=reverse)
        last = j
        assert bank.debit[ids[1]] == 3 * j
        for u, v in ((ids[0], ids[1]), (ids[1], ids[0])):
            assert bank.words(u).tolist().count(3 + list(a.priority[u]).index(v)) == j
        tests.append(
            {mode: M["price"](bank, ids, mode) for mode in ("", "outer", "near")}
        )
    bank.advance(reverse=reverse)
    assert bank.settled
    assert [bank.words(u).tobytes().hex() for u in ids] == row["words"]
    assert [
        bank.front[k, : bank.credit[u]].tolist() for k, u in enumerate(ids[:2])
    ] == row["front"]
    return tests


def acquire(case):
    a, ids = A["setup"](case["level"], case["side"], False, False)
    assert ids == case["ids"]
    result = {}
    for row in case["rows"]:
        if row["q"] != 342 or row["selector"] == "none":
            continue
        name = row["selector"] + str(row["d"])
        for reverse in (False, True):
            tests = trial(a, ids, row, reverse)
            assert result.setdefault(name, tests) == tests
    print(case["level"], case["side"], len(result), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    cases = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [acquire(case) for case in cases], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "prices.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
