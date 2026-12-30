"""Three source-only contrasts on a native bounded Level 202 patch."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parents[1] / "acquire.py"))
PARENT = RADAR["RADAR"]
WORK = RADAR["WORK"]


def capture(width):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    rig = RADAR["LAB"]["RIG"]["prepare"](width)
    chart, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    assert int(base.debit.sum()) == 0
    site = loc(c)
    x, r, _ = map(int, chart.near[site])
    assert site in chart.near[r] and b == 25 and x == loc(2)
    z = loc(7)
    assert z in chart.near[x]
    assert tuple(int(base.stock[j]) for j in (site, x, r, loc(b))) == (0, 1, 1, 0)
    names = [2 * int(h) + i for h in chart.names for i in (0, 1)]
    roster = {}

    def books(start, end):
        tape = PARENT["PRIORITY"]["FRESH"](start, end, chart)
        for h in tape:
            roster[str(h)] = PARENT["ROSTER"](chart, int(h))
        return {str(h): v.hex() for h, v in tape.items()}

    def price(bank, who):
        offers = []
        for n in (0, 1, 2):
            copy = reserve(bank, [who] * n)
            advance_reserved(copy, [who] * n, limit=0)
            invoice = WORK(copy, who)
            offers.append(books(bank, copy))
            if invoice is not None:
                return offers
            assert offers[-1] == {}
        raise AssertionError("No payable bid")

    rows = {}
    for mode in ("outside", "contact", "restored"):
        lower = int(mode == "restored")
        for initial in (lower, lower + 1):
            stock, hand = base.stock.copy(), base.hand.copy()
            stock[site] = initial
            hand[site] = 0
            hand[x] = list(chart.near[x]).index(site if mode == "contact" else z)
            hand[r] = list(chart.near[r]).index(site)
            labels = np.zeros_like(base.mask)
            labels[[site, x, r]] = [1, 4, 2]
            start = Settlement(replace(chart, stock=stock, hand=hand, mask=labels))
            for h in (b, c):
                roster[str(h)] = PARENT["ROSTER"](chart, h)
            fund = site if mode == "restored" else x
            before = [price(start, loc(h)) for h in (b, c)]
            out = reserve(start, [fund])
            advance_reserved(out, [fund], limit=0)
            if mode == "contact":
                out.advance()
                assert out.settled
            else:
                while out.credit[z] == 0:
                    assert not out.settled
                    out.advance(limit=1)
                assert out.credit[z] == 1
            row = {
                "before": before,
                "payments": books(start, out),
                "after": [price(out, loc(h)) for h in (b, c)],
            }
            if mode == "restored":
                copy = reserve(out, [r])
                advance_reserved(copy, [r], limit=0)
                assert WORK(copy, r) is not None
                row["r_probe"] = books(out, copy)
            rows[f"{mode}/{initial}"] = row
    return {
        "homes": dict(B=b, C=c, X=names[x], R=names[r], Z=names[z]),
        "roster": roster,
        "rows": rows,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Pass --record to create a missing archive."
        )
    data = capture(14)
    assert data == capture(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=9, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All six preparations and their work bids reproduce on collars 14 and 18.")
