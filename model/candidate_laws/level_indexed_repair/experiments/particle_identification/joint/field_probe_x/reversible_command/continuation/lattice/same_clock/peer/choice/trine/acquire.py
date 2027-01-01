"""Prepare one opening by paid contacts. Release one of four inquiries."""

import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "device.py"))
A = run_path(str(HERE.parent / "acquire.py"))
LAB = A["FREE"]["REG"]["RIG"]["LAB"]


def layout(width, sense, *, count=2, drain=False):
    a, ids = A["mesh"](width, sense)
    blocked = {-1, A["physical"](a, 0), A["physical"](a, a.bea)}
    cells = []

    def other(u, v):
        if u in blocked or v not in A["doors"](a, ids, u):
            raise ValueError
        return A["receivers"](a, ids, u, v)

    def install(u, v):
        x, eu = other(u, v)
        y, g = other(v, u)
        if drain:
            outlet = other(x, u)[1]
        branches = other(g, v)
        for i, j, k in product(range(2), repeat=3):
            names = dict(u=u, v=v, x=x, y=y, g=g, eu=eu, cu=other(eu, u)[i])
            if drain:
                names["outlet"] = outlet
            for side, r in enumerate(branches):
                e, s = other(r, g)[:: 1 - 2 * (j if side == 0 else k)]
                names["r" + str(side)] = r
                names["k" + str(side)] = s
                names["e" + str(side)] = e
            for a0, a1 in product(range(2), repeat=2):
                for q, port in enumerate((a0, a1)):
                    names["c" + str(q)] = other(
                        names["e" + str(q)], names["r" + str(q)]
                    )[port]
                if not blocked.intersection(names.values()) and len(
                    set(names.values())
                ) == len(names):
                    return names
        raise ValueError

    for u in sorted(ids, key=lambda x: (abs(x - (0 if width == 4 else 32670721)), x)):
        if u < 0 or u % 2 or u in blocked:
            continue
        for v in A["doors"](a, ids, u):
            try:
                cell = install(u, v)
            except (ValueError, KeyError):
                continue
            cells.append(cell)
            blocked.update(cell.values())
            break
        if len(cells) == count:
            break
    assert len(cells) == count
    hand, stock, mask = map(np.zeros_like, (a.hand, a.stock, a.mask))
    chart = {}
    for cell in cells:
        if drain:
            hand[ids[cell["x"]]] = A["doors"](a, ids, cell["x"]).index(cell["outlet"])
            # Keep the three empty readers from writing new pair pages.
            for role in ("x", "y", "outlet"):
                mask[ids[cell[role]]] = 7
        for name, (target, m, n) in D["template"]().items():
            u = cell[name]
            h = ids[u]
            hand[h] = A["doors"](a, ids, u).index(cell[target])
            stock[h] = n
            mask[h] = m
        for u in cell.values():
            chart[str(u)] = [
                [A["physical"](a, int(i)) for i in side[ids[u]]]
                for side in (a.near, a.priority)
            ]
    opening = replace(
        a, stock=stock, hand=hand, mask=mask, sources=np.flatnonzero(mask).tolist()
    )
    return opening, ids, cells, chart


def run(width, sense, *, opposite=False):
    a, ids, cells, chart = layout(width, sense)
    quiet = A["Settlement"](a).advance()
    assert not quiet.credit.any()
    local = [ids[u] for cell in cells for u in cell.values()]
    internal = [ids[c[k]] for c in cells for k in D["template"]()]
    assert len(set(local)) == 30
    records = {}
    fixed = None
    for name, axis, sign, ticket, flip in D["programs"]():
        phases = [
            D["schedule"](c, flip ^ (i if opposite else 0))
            for i, c in enumerate(D["source"](axis, sign, ticket))
        ]
        b = LAB["DRV"]["fork"](quiet)
        lab = LAB["Lab"](b, ids)
        for cell in cells:
            for code in D["SUPPLY"]:
                lab.funds(cell[code], 1)
        # The first twelve payments precede the choice of the switch.
        for t in range(2):
            for cell, plan in zip(cells, phases, strict=True):
                lab.command([ids[cell[key]] for key in plan[t]])
        for cell in cells:
            for key in D["RETIRE"]:
                lab.park(cell[key])
        assert not (b.page.any() or b.known.any() or b.credit[0] or b.credit[a.bea])
        assert b.stock[-1] == 16 and b.stock[:-1].max() == 1
        assert b.credit.sum() == b.debit.sum() == 22
        for cell in cells:
            assert all(
                b.mask[ids[cell[key]]] == 7
                for key in D["template"]()
                if key not in ("u", "v")
            )
        state = tuple(
            tuple(int(col[i]) for i in local)
            for col in (b.stock, b.hand, b.debit, b.credit)
        )
        if fixed is None:
            fixed = state
        assert state == fixed
        for label, choices in zip(D["AXES"], D["CHOICES"], strict=True):
            shot = LAB["DRV"]["fork"](b)
            app = LAB["Lab"](shot, ids)
            for cell, side in zip(cells, choices, strict=True):
                app.funds(cell["uv"[side]], 2)
            shot.progress[1] = 0
            assert (
                app.engine.advance(
                    ctypes.byref(app.view),
                    a.sink,
                    a.bea,
                    shot.front.shape[1],
                    sense < 0,
                    -1,
                )
                == 0
            )
            assert shot.settled and shot.stock[-1] == 16 and shot.debit.sum() == 30
            assert shot.credit.sum() == 30 and not shot.page[internal].any()
            assert not set(np.flatnonzero(shot.credit + shot.debit)).difference(local)
            records[name + label] = {
                str(u): shot.words(ids[u]).tobytes().hex()
                for cell in cells
                for u in cell.values()
            }
    print(width, sense, len(records), cells, flush=True)
    return dict(cells=cells, chart=chart, records=records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--opposite"]):
        raise SystemExit("Enable assertions. --record writes only a new archive.")
    opposite = sys.argv[1:] == ["--opposite"]
    rows = [run(*m, opposite=opposite) for m in A["MOUNTS"]]
    if opposite:
        # Disjoint components. Compare with the two corresponding halves.
        original = json.loads(decompress((HERE / "orders.json.gz").read_bytes()))
        for lab, base in zip(rows, original, strict=True):
            assert lab["chart"] == base["chart"] and lab["cells"] == base["cells"]
            for name, books in lab["records"].items():
                other = name[:-2] + str(1 - int(name[-2])) + name[-1]
                for block, key in zip(lab["cells"], (name, other), strict=True):
                    for site in block.values():
                        assert books[str(site)] == base["records"][key][str(site)]
        print("Opposite orders matched every local book.")
        sys.exit(0)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "orders.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
