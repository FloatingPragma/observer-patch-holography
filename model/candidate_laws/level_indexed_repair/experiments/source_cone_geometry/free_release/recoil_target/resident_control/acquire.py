"""Price a captured, diverted or directly replaced resident on the marked two-return bench."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

here = Path(__file__).resolve().parent
bench = here.parent
rig = run_path(str(bench / "acquire.py"))
lab, drive, settle, snap, price, doors = [
    rig[k] for k in ("LAB", "DRIVE", "reserve_and_settle", "snapshot", "price", "peers")
]
j, a, b, c, d, f, z = rig["OBS"]
n = rig["BENCH"]["N"]
refs = json.loads(gzip.decompress((bench / "books.json.gz").read_bytes()))


def cold_open(width, sense, codes, first):
    mesh, ids, starts = drive["mount"](width, sense, "flight", "V-first")
    assert starts == [1940] and not mesh.mask.any()
    stock, hand, bits = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[ids[b]], stock[ids[f]], stock[ids[c]] = 0, 1, 0
    assert stock[ids[a]] == stock[ids[n]] == 0 and stock[ids[j]] == 1
    for u, v in ((d, a), (f, b), (a, j), (b, j), (j, first), (c, z)):
        hand[ids[u]] = doors(u).index(v)
    for u, w in ((1940, codes[0]), (f, codes[1]), (a, 8), (b, 8), (j, 4)):
        bits[ids[u]] = w
    cold = lab["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, mask=bits)
    ).advance()
    assert cold.settled and not lab["book"](cold)
    return cold, ids


def observation(bank, ids):
    snapshot = snap(bank, ids)
    return dict(
        books=snapshot["books"],
        reports=snapshot["reports"],
        fullBookSHA256=snapshot["fullBookSHA256"],
        prices={str(u): price(bank, ids, u) for u in (a, b, c, n)},
    )


def run():
    rows = {}
    for width in (3, 4):
        for sense in (-1, 1):
            for codes in ((1, 2), (2, 1)):
                for first in (a, b):
                    cold, ids = cold_open(width, sense, codes, first)
                    other, src = (f, 1940) if first == a else (1940, f)
                    for method, target in (
                        ("capture", src),
                        ("direct", first),
                        ("park", n),
                    ):
                        ready = settle(cold, ids, [other, target])
                        before = observation(ready, ids)
                        assert observation(settle(ready, ids, []), ids) == before
                        active = settle(ready, ids, [j])
                        fresh = (
                            active.credit + active.debit - ready.credit - ready.debit
                        )
                        assert int(fresh.sum()) == sum(
                            int(fresh[ids[u]]) for u in (a, b, c, j)
                        )
                        after = observation(active, ids)
                        if method == "capture":
                            ref = refs[str(width)]["rows"][
                                f"{sense}/{codes[0]}/{first}"
                            ]
                            for actual, key in ((before, "before"), (after, "after")):
                                assert all(
                                    ref[key][k] == actual[k]
                                    for k in ("books", "reports", "fullBookSHA256")
                                )
                                assert all(
                                    ref["prices"][key][str(u)]
                                    == actual["prices"][str(u)]
                                    for u in (a, b, c)
                                )
                        rows[f"{width}/{sense}/{codes[0]}/{first}/{method}"] = [
                            before,
                            after,
                        ]
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        dict(plan=sha256((here / "PLAN.md").read_bytes()).hexdigest(), rows=run()),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = here / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "48 matched captured, directly loaded and parked preparations; all original records match."
    )
