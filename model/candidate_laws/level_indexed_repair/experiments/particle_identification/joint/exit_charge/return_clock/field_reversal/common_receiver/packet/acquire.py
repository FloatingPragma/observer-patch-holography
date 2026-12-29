"""Read complete delivered records on two ordered releases into one common vacancy."""

from dataclasses import replace
from itertools import permutations
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, R, M, A, B, Y, X = (COMMON[k] for k in ("LAB", "R", "M", "A", "B", "Y", "X"))
S, LEAD, BYPASS = COMMON["S"], COMMON["LEAD"], COMMON["BYPASS"]
SITES = sorted(set(COMMON["SITES"]) | set(BYPASS))
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def run(width):
    mesh, ids = LAB["geometry"](width, SITES)
    local = {j: u for u, j in ids.items()}
    rosters = {
        u: [S.chart(u), [local[j] for j in mesh.priority[ids[u]] if j >= 0]]
        for u in SITES
    }
    parked = (set(R) | set(LEAD[:-1]) | set(BYPASS[:-1])) - {A}
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in parked]] = 1
    aims = dict(zip(R, (R[1], A, B, A, B, R[4]), strict=True))
    aims.update(zip(LEAD[:-1], LEAD[1:]))
    aims.update(zip(BYPASS[:-1], BYPASS[1:]))
    aims.update({Y: X, X: Y})
    hand = np.zeros_like(mesh.hand)
    for u, v in aims.items():
        hand[ids[u]] = S.chart(u).index(v)
        assert mesh.near[ids[u], hand[ids[u]]] == ids[v]
    cases = {}
    arrangements = {"".join(map(str, p)): p for p in permutations((1, 2, 4))}
    arrangements.update({"none": (0, 0, 0), "reference": (0, 0, 0), "two": (0, 2, 4)})
    for marks, bits in arrangements.items():
        mask = mesh.mask.copy() if marks == "reference" else np.zeros_like(mesh.mask)
        for u, bit in zip((A, R[1], R[4]), bits, strict=True):
            assert not mask[ids[u]]
            mask[ids[u]] = bit
        bases = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=mask)).advance()
        for drive in ("near", "away", "off"):
            for order in ("pn", "np", "p", "n"):
                if len(order) == 1 and not (marks == "124" and drive == "off"):
                    continue
                bank = S.reserve(bases, ())
                events, snapshots, price = [], {}, {}

                def finish(name):
                    snapshots[name] = {}
                    for u in (A, B, R[4], Y):
                        i = ids[u]
                        pages = {}
                        for k, val in zip(PAIRS, bank.page[i], strict=True):
                            if val:
                                j, v = divmod(int(val), 1 << 32)
                                pages[k] = [local[v - 1], j]
                        snapshots[name][u] = [
                            int(bank.mask[i]),
                            pages,
                            list(map(int, bank.known[i])),
                        ]
                    if marks == "124" and len(order) == 2:
                        for u in (A, B):
                            i = ids[u]
                            probe = S.reserve(bank, [i] * 5)
                            attempts = []
                            while sum(item[0] == 0 for item in attempts) < 3:
                                before = LAB["lab"]["counts"](probe)
                                result = LAB["lab"]["mounted"](probe, [i])
                                assert result in (0, 8)
                                attempts.append(
                                    [result, LAB["lab"]["delta"](probe, before)]
                                )
                                if result == 8:
                                    S.advance_reserved(probe, [i], limit=0)
                            price.setdefault(name, {})[u] = attempts

                def step(sender, grants=(), free=False):
                    nonlocal bank
                    bank = LAB["fund"](bank, ids, grants)
                    raw = (
                        LAB["next_free"](bank)
                        if free
                        else LAB["issue"](bank, ids, [sender])
                    )
                    events.append([list(grants), raw])
                    return raw

                for j, branch in enumerate(order):
                    path = (R[0], R[1]) if branch == "p" else (R[5], R[4], B)
                    for k, u in enumerate(path):
                        step(u, [path[0]] if k == 0 else (), free=True)
                    finish("first" if j == 0 else "second")
                if drive != "off":
                    donor = Y if drive == "near" else X
                    step(donor, [donor, donor])
                    step(Y, [Y])
                    while True:
                        active = [u for u in SITES if u != A and bank.stock[ids[u]] > 1]
                        if not active:
                            break
                        assert len(active) == 1
                        step(active[0])
                finish("before")
                index = len(events)
                step(A, free=True)
                finish("after")
                step(B, free=True)
                finish("next")
                if len(order) == 2:
                    # Three new grants buy A a complete turn after B has
                    # already forwarded the original. Hold all other payers.
                    for n in range(3):
                        step(A, [A] * 3 if n == 0 else ())
                    finish("echo")
                cases[f"{marks}/{drive}/{order}"] = dict(
                    events=events, at=index, pages=snapshots, prices=price
                )
    return dict(roster=rosters, ring=R, rim=M, field=[X, Y], cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(3)
    assert data == run(6)
    LAB["archive"](HERE / "books.json.gz", data)
    print(len(data["cases"]), "packet and price comparisons agree on both collars.")
