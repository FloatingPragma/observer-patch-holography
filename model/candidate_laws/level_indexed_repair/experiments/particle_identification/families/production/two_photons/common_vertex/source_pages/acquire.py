"""Label both paid sources and read the first shared-label page at each catcher."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
VERTEX = run_path(str(HERE.parent / "acquire.py"))
LAB = VERTEX["LAB"]
S = LAB["S"]


def acquire(width, reverse_priority=False):
    prior = json.loads(gzip.decompress((VERTEX["PAIR"] / "books.json.gz").read_bytes()))
    sites = prior["sites"]
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    stations = np.array([ids[h] for h in sites])
    ring = stations[:6]
    cold = np.zeros_like(mesh.stock)
    cold[ring] = 1
    hands = np.zeros_like(mesh.hand)
    if reverse_priority:
        priority = mesh.priority.copy()
        priority[ring] = priority[ring, ::-1]
        assert np.all(priority[ring] >= 0)
        mesh = replace(mesh, priority=priority)
    for i, catcher in enumerate(sites[6:12]):
        hands[ids[catcher]] = S.chart(catcher).index(sites[12 + 2 * i])
    lookup = {int(h): i for i, h in enumerate(stations)}

    def snapshot(bank):
        assert bank.settled and not bank.stock[mesh.sink]
        rows = {}
        for i, h in enumerate(stations):
            w = bank.words(h)
            if len(w):
                value = int(bank.page[h, 0])
                stamp = [lookup[(value & 0xffffffff) - 1], value >> 32] if value else None
                rows[str(i)] = [w.tobytes().hex(), stamp]
        assert sum(len(row[0]) // 2 for row in rows.values()) == len(bank.tape)
        return rows

    result = {}
    for n, opening in enumerate(product(range(3), repeat=6)):
        hands[ring] = opening
        for a in range(3):
            b = a + 3
            cases = {}
            for guard in ((4,) if reverse_priority else (0, 4)):
                marks = np.zeros_like(mesh.mask)
                marks[ring[a]], marks[ring[b]] = 1, 2
                marks[stations[6:12]] = guard
                for order, admissions in (("joint", (a, b)), ("ab", (a,)), ("ba", (b,))):
                    stock = cold.copy()
                    stock[ring[list(admissions)]] += 1
                    bank = S.Settlement(replace(mesh, hand=hands, stock=stock, mask=marks)).advance()
                    assert bank.settled
                    if order != "joint":
                        assert np.all(bank.stock[ring] == 1) and bank.stock[stations[6:12]].sum() == 1
                        extra = [ring[b if order == "ab" else a]]
                        bank = S.reserve(bank, extra)
                        S.advance_reserved(bank, extra)
                    cases[f"{guard}/{order}"] = snapshot(bank)
            result[f"{n}/{a}"] = cases
    return result


if __name__ == "__main__":
    reverse = "--reverse-priority" in sys.argv
    if reverse:
        sys.argv.remove("--reverse-priority")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    records = acquire(4, reverse)
    assert records == acquire(6, reverse)
    data = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / ("held.json.gz" if reverse else "books.json.gz")
    if sys.argv[1:]:
        with dest.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == data
    print(len(records), "matched openings and axes; six preparations each, two collars")
