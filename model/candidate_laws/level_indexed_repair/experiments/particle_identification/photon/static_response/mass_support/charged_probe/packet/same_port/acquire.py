"""Challenge two calibrated launchers through one receiver's physical incident door."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
S = LAB["S"]
counts, delta, mounted = (LAB[k] for k in ("counts", "delta", "mounted"))
INK = {"plain": (0, 0), "marked": (1, 2), "swapped": (2, 1)}


def acquire(width):
    mesh, ids, orig = LAB["OLD"]["LAB"]["setup"](202, width)
    sites = orig["sites"]
    a, x, y, p, _, _, r = sites[:7]
    sources = {"plus": p, "minus": r, "payer": a, "local": x, "off": None}
    charts, rows = {}, {}
    names = {i: u for u, i in ids.items()}

    def fund(bank, who):
        chosen = [ids[u] for u in who]
        cp = S.reserve(bank, chosen)
        S.advance_reserved(cp, chosen, limit=0)
        return cp

    def bid(bank, u):
        before = counts(bank)
        status = int(mounted(bank, [ids[u]]))
        book = delta(bank, before)
        assert status in (0, 8) and bool(book) == (status == 0)
        return [status, book]

    def panel(bank, observers):
        offers = {}
        for u in observers:
            tasks = []
            for n in range(3):
                tasks.append(bid(fund(bank, [u] * n), u))
                if tasks[-1][0] == 0:
                    break
            assert tasks[-1][0] == 0
            offers[str(u)] = tasks
        return offers

    def inquiry(bank):
        probe = fund(bank, [a])
        shots = [bid(probe, u) for u in (a, r)]
        charges = [int(probe.credit[ids[u]]) for u in (a, x)]
        probe = fund(probe, [a])
        shots.extend(bid(probe, a) for _ in range(2))
        return dict(shots=shots, middle=charges, closing=int(probe.credit[ids[x]]))

    for priority in (0, 1):
        order = mesh.priority.copy()
        if priority:
            for j, allowed in enumerate(order):
                payers = [int(v) for v in allowed if v >= 0][::-1]
                order[j] = payers + [-1] * (3 - len(payers))
        touched = set(sites).union(*(S.chart(h) for h in sites))
        charts[str(priority)] = {
            str(h): [
                list(S.chart(h)),
                [names[int(i)] for i in order[ids[h]] if i >= 0],
            ]
            for h in touched
        }
        for guide in ("direct", "used"):
            for ink, (pm, rm) in INK.items():
                stock = np.zeros_like(mesh.stock)
                stock[[ids[u] for u in sites[:12]]] = 1
                stock[[ids[a], ids[r]]] = 0
                hand = np.zeros_like(mesh.hand)
                hand[[ids[u] for u in sites[:12]]] = orig["initial"]
                ring = sites[:6]
                for j, u in enumerate(ring):
                    v = x if u == y else ring[(j + 1) % 6]
                    hand[ids[u]] = S.chart(u).index(v)
                hand[ids[r]] = S.chart(r).index(a)
                mask = np.zeros_like(mesh.mask)
                mask[ids[p]], mask[ids[r]] = pm, rm
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, mask=mask, priority=order)
                ).advance()
                funding = [a, r] if guide == "direct" else [r, r]
                prepared = fund(cold, funding)
                prep = [] if guide == "direct" else [bid(prepared, r)]
                before = counts(prepared)
                prepared.advance()
                assert prepared.settled and not delta(prepared, before)
                quiet = panel(prepared, sites)
                for setting, u in sources.items():
                    bank = fund(prepared, [] if u is None else [u])
                    start = counts(bank)
                    cuts = []
                    while True:
                        prefix = delta(bank, start)
                        cut = dict(
                            book=prefix,
                            offers=panel(bank, sites),
                            clock=[int(bank.credit[ids[h]]) for h in (x, y)],
                        )
                        if int(bank.credit[ids[x]]) == 2:
                            cut["inquiry"] = inquiry(bank)
                        cuts.append(cut)
                        if int(bank.credit[ids[x]]) == 2:
                            break
                        total = int(bank.debit.sum())
                        while not bank.settled and total == int(bank.debit.sum()):
                            bank.advance(limit=1)
                        if total == int(bank.debit.sum()):
                            break
                    bank.advance()
                    assert bank.settled
                    rows[f"{priority}/{guide}/{ink}/{setting}"] = dict(
                        grants=funding,
                        launch=[] if u is None else [u],
                        prep=prep,
                        quiet=quiet,
                        cuts=cuts,
                        complete=delta(bank, start),
                    )
    return dict(sites=sites, charts=charts, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("60 preparations reproduce on both Level 202 collars.")
