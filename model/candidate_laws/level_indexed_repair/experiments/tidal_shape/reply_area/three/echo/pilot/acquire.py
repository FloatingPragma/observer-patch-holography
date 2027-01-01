"""Fresh freely funded releases, preserving the same preparation and two priorities."""

from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BRANCH = HERE.parent / "branch"
OPEN = run_path(str(BRANCH / "acquire.py"))["opening"]


def measure(base, added, extra, reverse):
    payer = base["sites"][13]
    a, ids, bank = OPEN(payer, base["priority"], extra, added, reverse)
    assert ids == base["sites"] and a.sink == base["sink"]
    assert a.near[ids].tolist() == base["doors"]
    assert a.priority[ids].tolist() == base["incoming"]
    assert [a.address(u) for u in ids] == base["addresses"]
    assert a.hand[ids].tolist() == base["first"]
    assert a.stock[ids].tolist() == [1 + extra * (u == payer) for u in ids]
    return [bank.words(u).tobytes().hex() for u in ids]


def collect(short):
    records = json.loads(decompress((BRANCH / "books.json.gz").read_bytes()))
    out = []
    for i, (payer, priority, added) in enumerate(
        product((19, 21), (False, True), (False, True))
    ):
        base = records[i]
        assert base["sites"][13] == payer and base["priority"] == priority
        step = 3 * (29778 if added else 5894)
        m = step // 3
        doses = (
            (300 + m - 1, 300 + m, 600, 600 + m)
            if short
            else (300 + step // 2, 300 + step - 1, 300 + step, 300 + 2 * step)
        )
        for extra in doses:
            books = measure(base, added, extra, False)
            assert books == measure(base, added, extra, True)
            out.append([payer, priority, added, extra, books])
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")

    for short in (False, True):
        data = collect(short)
        path = HERE / ("short.json.gz" if short else "free.json.gz")
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(data, compresslevel=5, mtime=0))
        assert decompress(path.read_bytes()) == data
    print("64 releases under both traversals agree.")
