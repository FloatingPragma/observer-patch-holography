"""Run the registered two-return comparison to settlement with native service."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "passive_run.py"))
BOOKS = run_path(str(HERE.parent / "passive.py"))


def collect(gate=False, test=False):
    if test and not gate:
        raise ValueError("The test extends the empty S control.")
    amounts, doors = LAB["openings"]()[84]
    data = {}
    for level, reverse in ((5, False), (202, False), (202, True)):
        prefix = f"{level}/{int(reverse)}"
        base, nodes, units, shifts, sources = LAB["prepare"](level, reverse)
        _, at = BOOKS["layout"](level, False)
        local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
        start = LAB["FULL"]["launch"](base, nodes, units, amounts, local)
        sites = {at[u]: nodes[at[u]] for u in (1937, 2032, 2039, 1993, 1576, 1583, 1942)}
        a, d, c, q, x, _, w = sites.values()
        if gate:
            sites[at[1941]] = s = nodes[at[1941]]
            assert start.a.stock[s] == 1
        assert all(start.a.stock[u] == 1 for u in (c, q, d))
        assert set(start.a.priority[d]) == {a, c, q}
        assert set(start.a.priority[a]) == {x, d, w}
        for index, order in enumerate(permutations((x, d, w))):
            for resident, left, right in product(range(2), range(3), range(3)):
                calibration = not resident and left == right and left != 2
                if gate and calibration == test:
                    continue
                stock, hand = start.a.stock.copy(), start.a.hand.copy()
                if gate:
                    stock[s] = 0
                stock[d] = resident
                for u, setting in ((c, left), (q, right)):
                    if setting == 1:
                        continue
                    target = list(start.a.near[u]).index(d)
                    if setting == 2:
                        stock[u] = 0
                        target = (target + 1) % 3
                    hand[u] = target
                priority = start.a.priority.copy()
                priority[d] = (a, c, q)
                priority[a] = order
                mask = start.a.mask.copy()
                mask.fill(0)
                mask[sources] = (1, 2, 4, 8)
                law = type(start)(replace(start.a, stock=stock, hand=hand, mask=mask,
                                          priority=priority, sources=sources))
                law.advance(reverse=reverse)
                assert law.settled
                key = f"{prefix}/{index}/{resident}/{left}/{right}"
                data[key] = {u: law.words(i)[:32].tobytes().hex() for u, i in sites.items()}
            print(prefix, index, 16 if test else 2 if gate else 18, "settled", flush=True)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    flags = sys.argv[1:]
    modes = set(flags) - {"--record"}
    if not __debug__ or modes not in (set(), {"--gate"}, {"--test"}):
        raise SystemExit("Use assertions. Select --gate or --test. --record creates a missing archive.")
    raw = collect(bool(modes), "--test" in modes)
    path = HERE / ("test.json.gz" if "--test" in modes else "gate.json.gz" if modes else "returns.json.gz")
    if "--record" in flags:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(raw), path.stat().st_size, sha256(raw).hexdigest())
