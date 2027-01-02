"""Repurchase the two neighbouring arms and test supplier B on independent copies."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
LAB, Q = A["LAB"], A["Q"]
CASES = tuple(product((202, 5), (0, 1), Q["LAB"]["SETTINGS"]))
PLAN = "b509419d6b85c5dd6e7bbec70b5cea611f1e43aa465da87597295c18787c6910"


def chunk(selected):
    src = run_path(str(LAB["LAB"] / "acquire.py"))
    archive = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    results = []
    for n, scan, t in selected:
        _, readers, circuits, chart, sites = layouts[n]
        groups = LAB["appointments"](readers, circuits)
        bank, nodes, early = src["prepare"](
            n, bool(scan), chart, sites, circuits, t, src["SP"]["RIG"]["TABLE"]
        )
        row = archive[f"{n}/{scan}"][t]
        assert early == row[0]
        books, _ = Q["validate_release"](chart, circuits, t, row)
        keys = sorted(chart)
        initial = [[int(bank.stock[nodes[v]]), int(bank.hand[nodes[v]])] for v in keys]
        start = bank.credit + bank.debit

        def page(v):
            return bank.words(nodes[v])[start[nodes[v]] :].tobytes()

        u, _, primary, _ = readers[1]
        slot = 3 + chart[u][1].index(primary)
        marks = []
        for k in range(1, Q["LAB"]["COUNT"][n] + 1):
            while sum(w % 8 == slot for w in page(u)) < k:
                assert not bank.settled
                bank.advance(limit=1, reverse=bool(scan))
            assert all(books[v].startswith(page(v)) for v in keys)
            offers = [
                [
                    A["purchase"](
                        src["PRICE"]["K"], bank, nodes, group, 20, pair_only=control
                    )
                    for control in (False, True)
                ]
                for group in groups
            ]
            marks.append([[len(page(v)) for v in keys], offers])
        bank.advance(reverse=bool(scan))
        assert bank.settled and all(books[v] == page(v) for v in keys)
        results.append([n, scan, t, initial, marks])
    return results


def main():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for part in pool.map(
            chunk, [CASES[i : i + 8] for i in range(0, len(CASES), 8)]
        ):
            rows.extend(part)
            if len(rows) % 32 == 0:
                print(len(rows), "releases", flush=True)
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "offers.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
