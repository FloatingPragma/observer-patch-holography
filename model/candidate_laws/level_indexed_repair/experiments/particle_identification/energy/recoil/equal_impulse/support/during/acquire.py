"""Push on an exterior support during the two independently identifiable target flights."""

from copy import deepcopy
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from acquire import fixture, whole  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402


def run(load_control=False):
    guide, sites, setting = fixture(2000)
    core = sites | {u ^ 1 for u in sites}
    for _ in range(4):
        core |= {v for u in core for v in whole.chart(u) if not whole.drain(v // 2)}
    shell = {v for u in core for v in whole.chart(u) if not whole.drain(v // 2)} - core
    area = core | shell
    mesh = whole.native_map(area)
    names = {h: i for i, h in enumerate(mesh.names)}
    loc = {u: 2 * names[u // 2] + u % 2 for u in area}
    phys = {i: u for u, i in loc.items()}
    ring = guide["ring"]
    traps = {v["trap"] ^ j for v in guide["ports"].values() for j in (0, 1)}
    stock = mesh.stock.copy()
    for u in traps | shell:
        stock[loc[u]] = 0
    seen = set()

    def bid(bank, u):
        i = loc[u]
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        a = ctypes.c_int32(i)
        err = native().mounted(
            ctypes.byref(view),
            mesh.sink,
            mesh.bea,
            bank.front.shape[1],
            ctypes.addressof(a),
            1,
        )
        assert err in (0, 8)
        if err:
            return None
        word = int(bank.words(i)[-1])
        v = whole.chart(u)[word]
        j = loc[v]
        seen.update((u, v))
        return [
            u,
            v,
            word,
            int(bank.words(j)[-1]),
            int(bank.debit[i]),
            int(bank.credit[j]),
        ]

    def pages(bank):
        return {
            phys[int(i)]: bank.words(int(i)).tobytes().hex()
            for i in np.flatnonzero(bank.debit + bank.credit)
        }

    def free_step(bank):
        before, credit = bank.sent.copy(), bank.credit.copy()
        bank.advance(limit=1)
        diff = bank.sent - before
        rows = []
        for i in np.flatnonzero(diff.sum(axis=1)):
            u = phys[int(i)]
            for k in np.flatnonzero(diff[i]):
                v = whole.chart(u)[int(k)]
                assert v in area and mesh.near[i, k] == loc[v]
                seen.update((u, v))
                rows.append([u, int(k), int(bank.sent[i, k]), int(credit[i]), v])
        return rows

    def science(bank, donors, visits):
        occ = {t: int(bank.stock[loc[t]]) for t in shell | traps if bank.stock[loc[t]]}
        assert bank.settled and not bank.stock[-1] and sum(occ.values()) == len(donors)
        return dict(donors=donors, pages=pages(bank), visits=visits, occupiedTraps=occ)

    def push(bank, x, r):
        whole.advance_reserved(bank, [loc[x]], limit=0)
        t = bid(bank, x)
        assert t[:2] == [x, r]
        return t

    def measure(bank, x, r):
        out = {}
        for hit in (0, 1):
            child = deepcopy(bank)
            t = push(child, x, r) if hit else None
            jobs = []
            while (w := bid(child, r)) is not None:
                jobs.append(w)
            out[hit] = [t, jobs]
        return out

    rows = {}
    for inlet in (2, 4):
        node = guide["ports"][inlet]
        f = ring[inlet]
        g = node["gate"]
        r = ring[(inlet + 1) % 6]
        n = ring[(inlet + 2) % 6]
        (x,) = set(whole.chart(r)) - {n, f}
        for load in (1, 2):
            for mode in ("preturn",) if load_control else ("hit", "preturn", "shadow"):
                donors = [2027, 2026][:load] + (
                    [node["donors"][0]] if mode == "hit" else []
                )
                hand = mesh.hand.copy()
                for u, k in setting.items():
                    for lane in (0, 1):
                        hand[loc[u ^ lane]] = k
                hand[loc[x]] = whole.chart(x).index(r)
                if mode != "hit":
                    for u in (f, g):
                        hand[loc[u]] = (hand[loc[u]] + 1) % 3
                if mode == "shadow":
                    hand[loc[r]] = (hand[loc[r]] + 1) % 3
                base = whole.Settlement(replace(mesh, hand=hand, stock=stock))
                extra = [r] if load_control else []
                bank = whole.reserve(base, [loc[u] for u in [*donors, x, x, *extra]])
                whole.advance_reserved(bank, [loc[u] for u in donors], limit=0)
                visits = []
                panels = {"pre": measure(bank, x, r)}
                continuation = None
                while not bank.settled:
                    tick = free_step(bank)
                    visits.append(tick)
                    match = [(u, v) for u, _, _, _, v in tick if f in (u, v)]
                    if match:
                        ((s, t),) = match
                        incoming = t == f
                        number = int((bank.credit if incoming else bank.debit)[loc[f]])
                        panels[("in" if incoming else "out") + str(number)] = measure(
                            bank, x, r
                        )
                        if (
                            incoming
                            and s == ring[(inlet - 1) % 6]
                            and continuation is None
                        ):
                            child = deepcopy(bank)
                            installed = []
                            calibration = None
                            if load_control:
                                assert (
                                    child.stock[loc[r]] == 1
                                    and not child.credit[loc[r]]
                                )
                                whole.advance_reserved(child, [loc[r]], limit=0)
                                turn = bid(child, r)
                                assert turn[:2] == [r, n] and child.stock[loc[r]] == 1
                                installed.append([[r, turn[2], 1, 0, n]])
                                calibration = dict(
                                    ticket=turn, after=measure(child, x, r)
                                )
                            probe = push(child, x, r)
                            # X is quiescent on the scientific prefix. Its sole new
                            # surplus arrives at R through a genuine bilateral issue.
                            continued = []
                            while not child.settled:
                                continued.append(free_step(child))
                                assert len(continued) < 200
                            continuation = dict(
                                probe=probe,
                                cut=pages(bank),
                                result=science(
                                    child,
                                    [*donors, *extra, x],
                                    [
                                        *visits,
                                        *installed,
                                        [[probe[0], probe[2], 1, 0, probe[1]]],
                                        *continued,
                                    ],
                                ),
                            )
                            if calibration is not None:
                                continuation["calibration"] = calibration
                panels["post"] = measure(bank, x, r)
                assert continuation is not None
                rows[f"{inlet}/{load}/{mode}"] = dict(
                    panels=panels,
                    science=science(bank, donors, visits),
                    live=continuation,
                )
    return dict(
        ports=guide["ports"],
        ring=ring,
        rows=rows,
        shell=sorted(shell),
        traps=sorted(traps),
        near={u: whole.chart(u) for u in seen},
        priority={u: whole.priorities(u) for u in seen},
    )


if __name__ == "__main__":
    args = set(sys.argv[1:])
    assert __debug__ and args <= {"--record", "--load"}
    active = "--load" in args
    raw = json.dumps(run(active), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("load.json.gz" if active else "books.json.gz")
    if "--record" in args and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced the in-flight and clearance support assays and all live continuations."
    )
