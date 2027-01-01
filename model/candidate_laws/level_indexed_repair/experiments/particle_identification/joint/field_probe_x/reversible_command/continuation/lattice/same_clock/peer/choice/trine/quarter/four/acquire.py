"""Run the same four disjoint sources together on three placements."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "device.py"))
BASE = run_path(str(HERE.parent / "acquire.py"))
T = BASE["L"]["T"]
D, LAB = T["D"], T["LAB"]
register = run_path(str(HERE.parent / "after/request/register.py"))["register"]


def prepare(quiet, ids, cells, cfg, gates):
    b = LAB["DRV"]["fork"](quiet)
    lab = LAB["Lab"](b, ids)
    plans = [D["schedule"](c, g) for c, g in zip(cfg, gates, strict=True)]
    for cell in cells:
        for role in D["SUPPLY"]:
            lab.funds(cell[role], 1)
    for k in range(2):
        for cell, plan in zip(cells, plans, strict=True):
            lab.command([ids[cell[t]] for t in plan[k]])
    for cell in cells:
        for role in D["RETIRE"]:
            lab.park(cell[role])
        assert all(
            b.mask[ids[cell[role]]] == 7
            for role in D["template"]()
            if role not in ("u", "v")
        )
    assert not b.page.any() and b.stock[-1] == 32 and b.stock[:-1].max() == 1
    assert b.credit.sum() == b.debit.sum() == 44
    return b


def report(b, ids, c, r):
    """A direct V comparison followed by a blind writer report."""
    lab = LAB["Lab"](b, ids)
    y, g, v = [c[k] for k in ("y", "g", "v")]
    before = b.credit + b.debit
    assert b.credit[b.a.bea] == 0
    for u, n in ((y, 1), (g, 3), (v, 2), (y, 3)):
        lab.funds(u, n + 1 - int(b.stock[ids[u]]))
        lab.command([ids[u]] * n)
    assert b.credit[ids[r]] == 2 and b.credit[0] == 1
    return dict(added=lab.pages(before), front=b.front[1, :2].tolist())


def trial(width, sense):
    a, ids, cells, chart = T["layout"](width, sense, count=4)
    c = cells[0]
    y = c["y"]
    (r,) = [u for u in chart[str(y)][0] if u > 0 and str(u) not in chart]
    a.hand[ids[y]] = chart[str(y)][0].index(r)
    a, ids = register(a, ids, readers=(c["e1"], r))
    quiet = T["A"]["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    roster = [ids[x] for cell in cells for x in cell.values()]
    assert len(set(roster)) == 60
    station = {int(u): ids[int(u)] for u in chart}
    rows = []
    for cfg, gates, sides in Q["coverage"]():
        b = prepare(quiet, ids, cells, cfg, gates)
        shot = BASE["release"](b, ids, cells, sides, sense)
        assert int(shot.credit.sum()) == 60
        assert set(np.flatnonzero(shot.credit + shot.debit)) <= set(roster)
        record = dict(
            words={str(u): shot.words(i).tobytes().hex() for u, i in station.items()}
        )
        if sides[0] and not gates[0]:
            record["report"] = report(shot, ids, c, r)
            assert record["report"]["front"] == [0, cfg[0][2]]
        rows.append(record)
    for row in rows:
        for u in row.get("report", {}).get("added", {}):
            if u not in chart:
                chart[u] = [
                    [T["A"]["physical"](a, int(i)) for i in side[ids[int(u)]]]
                    for side in (a.near, a.priority)
                ]
    print(width, sense, r, len(rows), flush=True)
    return dict(mount=[width, sense], cells=cells, chart=chart, receiver=r, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    data = [trial(*m) for m in T["A"]["MOUNTS"]]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest())
