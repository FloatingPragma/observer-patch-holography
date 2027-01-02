"""Use the original A20 B4 W8 policy on no-launch and double-launch copies."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "acquire.py"))
LAB, Q = TEST["LAB"], TEST["Q"]
PATH = HERE / "references.json.gz"
PLAN = "5c1d1ded5bdd41f24f99d27bfd7674ef55f67e59ef7ba8622da0703d7c420f4b"
CASES = tuple(product((202, 5), (0, 1), ("---", "bbb")))


def run():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    src = run_path(str(LAB["LAB"] / "acquire.py"))
    archive = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    results = []
    for n, scan, setting in CASES:
        _, readers, circuits, chart, sites = layouts[n]
        groups = LAB["appointments"](readers, circuits)
        bank, nodes, early = src["prepare"](
            n, bool(scan), chart, sites, circuits, setting, src["SP"]["RIG"]["TABLE"]
        )
        row = archive[f"{n}/{scan}"][setting]
        assert row[0] == early
        books, _ = Q["validate_release"](chart, circuits, setting, row)
        keys = sorted(chart)
        before = [[int(bank.stock[nodes[v]]), int(bank.hand[nodes[v]])] for v in keys]
        start = bank.credit + bank.debit

        def book(v):
            return bank.words(nodes[v])[start[nodes[v]] :].tobytes()

        u, _, primary, _ = readers[1]
        slot = 3 + chart[u][1].index(primary)
        marks = []
        for k in range(1, Q["LAB"]["COUNT"][n] + 1):
            while sum(z % 8 == slot for z in book(u)) < k:
                assert not bank.settled
                bank.advance(limit=1, reverse=bool(scan))
            assert all(books[v].startswith(book(v)) for v in keys)
            lengths = [len(book(v)) for v in keys]
            orders = [
                TEST["purchase"](src["PRICE"]["K"], bank, nodes, g, 20) for g in groups
            ]
            marks.append([lengths, orders])
        bank.advance(reverse=bool(scan))
        assert bank.settled and all(book(v) == books[v] for v in keys)
        results.append([n, scan, setting, before, marks])
        print(n, scan, setting, len(marks), flush=True)
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once for an absent archive.")
    raw = run()
    if sys.argv[1:]:
        with PATH.open("xb") as target:
            target.write(compress(raw, mtime=0))
    assert decompress(PATH.read_bytes()) == raw
    print(sha256(raw).hexdigest())
