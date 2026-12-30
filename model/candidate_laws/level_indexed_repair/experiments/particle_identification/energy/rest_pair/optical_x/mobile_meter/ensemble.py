"""Read each receiving group on every enrolled phase by ordinary native issues."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
G = A["G"]
X, P, Y, GUIDE, END, REMOTE, OUT = [
    G[k] for k in ("X", "P", "Y", "GUIDE", "END", "REMOTE", "OUT")
]
PHASES = G["phases"]()
WATCH = (*REMOTE, *OUT)


def phase_sample(parent, buyer):
    lab = A["Lab"](A["clone"](parent.b, parent.ids, space=30000), parent.ids)
    b = lab.b
    assert b.stock[lab.ids[buyer]] == 2 and b.stock[lab.ids[X]] == 0
    lab.park(buyer)
    # All workers must have their one resident to follow a single surplus. The
    # paid standardization also sets a common start for the first phase.
    setup = lab.standard("split")
    first = lab.price_state(WATCH)
    initial = {u: [int(b.debit[lab.ids[u]]), int(b.credit[lab.ids[u]])] for u in WATCH}
    admissions = []
    for phase in PHASES:
        aligning = bytearray()
        for u, k in zip(REMOTE, phase):
            i = lab.ids[u]
            while b.hand[i] != k:
                lab.funds(u, 1)
                lab.command([i])
                t = lab.ticket(u)
                aligning.extend(t[2:4])
                lab.park(t[1])
        # Redeem the parked unit at its receiving station. No other grant is
        # supplied from this point to the external receipt.
        b.stock[b.a.sink] -= 1
        lab.funds(buyer, 1)
        u = buyer
        science = bytearray()
        while u in REMOTE:
            i = lab.ids[u]
            lab.command([i])
            t = lab.ticket(u)
            science.extend(t[2:4])
            u = t[1]
        assert u in OUT
        lab.park(u)
        admissions.append([aligning.hex(), science.hex()])
    final = {u: [int(b.debit[lab.ids[u]]), int(b.credit[lab.ids[u]])] for u in WATCH}
    return dict(
        standard=first, setup=setup, initial=initial, final=final, shots=admissions
    )


def campaign(width, sense):
    b, ids, source = A["TRAP"]["mounted"](width, sense, "flight", X)
    lab = A["Lab"](A["clone"](b, ids), ids)
    setup = []
    for u, v in zip(GUIDE, (*GUIDE[1:], END)):
        lab.face(u, v, setup)
    b = lab.b
    lab.funds(X, 1)
    b.progress[1] = 0
    path = []
    results = {}
    for _ in range(45):
        prior = b.debit.copy()
        assert (
            lab.engine.advance(
                ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
            )
            == 0
        )
        for i in np.flatnonzero(b.debit != prior):
            t = lab.ticket(lab.names[int(i)])
            path.append(t)
            if t[0] == X:
                lab.park(X)
            if t[1] in (P, Y):
                results[str(t[1])] = phase_sample(lab, t[1])
            if t[0] == Y:
                lab.park(t[1])
        if b.settled:
            break
    assert b.settled and len(results) == 2
    return dict(source=source, setup=setup, path=path, results=results)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for width in (3, 4):
        for sense in (-1, 1):
            print("phase survey", width, sense, flush=True)
            data[f"{sense}/{width}"] = campaign(width, sense)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "phases.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All physical setup and single-unit outlet payments reproduced.")
