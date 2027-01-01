"""Read one pair per native purchase, including all marks before the new grants."""

from dataclasses import replace
from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SETUP = run_path(str(HERE.parents[2] / "pulse" / "acquire.py"))
NATIVE = SETUP["LAB"]["NATIVE"]
LAB = NATIVE["LAB"]
SOURCE = SETUP["SOURCE"]
BUYERS = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)


def observe(pair, priority, reverse, stress):
    physical = LAB["prepare"](202, seed=1477)
    stock = np.zeros_like(physical.stock)
    stock[list(LAB["layers"](physical))] = 1
    if priority:
        physical.priority[27] = physical.priority[27, ::-1].copy()
    mesh, ix = NATIVE["swap"](
        replace(physical, stock=stock, mask=np.zeros_like(physical.mask)), *pair
    )
    assert (ix[pair[0]], ix[pair[1]]) == (0, mesh.bea)
    assert all(mesh.address(ix[u]) == physical.address(u) for u in range(mesh.sink))

    def relabel(funds):
        return {int(ix[u]): v for u, v in funds.items()}

    def clear(base, funds):
        order = relabel(funds)
        new = LAB["reserve"](base, order)
        LAB["advance_reserved"](new, order, reverse=reverse)
        assert new.settled and not new.remaining
        return new

    bank = clear(LAB["Settlement"](mesh).advance(), {5: 97})
    stop = bank.credit[ix[18]]
    bank = LAB["reserve"](bank, relabel({9: 1, 18: 1}))
    LAB["advance_reserved"](bank, relabel({9: 1}), limit=0)
    while bank.credit[ix[18]] == stop:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    LAB["advance_reserved"](bank, relabel({18: 1}), reverse=reverse)
    assert bank.settled and not bank.remaining
    opened = clear(bank, {0: 1})
    results = {}
    for arm in "ABC" if stress else "AB":
        name = SOURCE[arm]
        funds = dict(zip((5, 12, 25, 35, 27), map(int, name.split(",")), strict=True))
        cut = clear(clear(opened, {u: n for u, n in funds.items() if n}), {7: 1})
        assert cut.credit[ix[18]] == 57
        start = cut.credit + cut.debit
        for u, x in NATIVE["SOURCE"][name]["start"].items():
            h = ix[int(u)]
            assert x == [cut.credit[h], cut.debit[h], cut.stock[h], cut.hand[h]]
        if stress:
            results[arm] = {
                str(ix[h]): cut.words(h).tobytes().hex() for h in np.flatnonzero(start)
            }
        menu = {arm: ()}
        if arm == "A":
            menu.update({str(u): (u,) for u in (0, 5, 14)})
        if stress:
            menu = {
                arm + "/" + str(i) + "-" + str(j): (i, j)
                for i, j in combinations(BUYERS, 2)
            }
        for key, extras in menu.items():
            grants = dict.fromkeys(BUYERS, 7)
            grants[14] += 1
            grants[46] -= 1
            for u in extras:
                grants[u] += 1
            result = clear(cut, grants)
            names = np.flatnonzero(start != result.credit + result.debit)
            roster = {
                int(ix[h]): [
                    physical.near[ix[h]].tolist(),
                    physical.priority[ix[h]].tolist(),
                ]
                for h in names
            }
            books = {}
            for h in names:
                u = int(ix[h])
                words = result.words(h)[start[h] :].tobytes()
                assert all(d < 6 for d in words)
                books[u] = SOURCE["answer"](u, words, roster)
            digest = sha256(
                json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            results[key] = [digest] + [
                result.front[i, : result.credit[ix[v]]].tolist()
                for i, v in enumerate(pair)
            ]
    return results


def main():
    rows = {}
    for mode in (0, 1):
        rows[str(mode)] = {}
        for pair in ((186, 5), (186, 27), (10, 131), (170, 131)):
            cases = observe(pair, mode, False, False)
            assert cases == observe(pair, mode, True, False)
            rows[str(mode)][str(pair[0]) + "-" + str(pair[1])] = cases
            print(mode, pair, "five preparations, both traversals", flush=True)
    panel = observe((186, 5), False, False, True)
    assert panel == observe((186, 5), False, True, True)
    rows["opening"] = {key: panel.pop(key) for key in "ABC"}
    assert len(panel) == 198
    rows["stress"] = panel
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "records.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(payload)
    assert decompress(path.read_bytes()) == payload
    print("All 198 further purchases", sha256(payload).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
