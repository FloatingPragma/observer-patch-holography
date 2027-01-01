"""Arm all four rings once. Each further grant uses only the owner's first receipt."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import ctypes
from dataclasses import replace

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
C = run_path(str(HERE / "check.py"))
L = A["L"]


def run(lab, tag, word, q, reverse):
    mesh, stages, out, end = lab
    orders = list(L["grants"](stages, word, out, q))
    mask = mesh.mask.copy()
    mask[mesh.sources] = [3 + 4 * int(i) for i in tag]
    funds = mesh.stock.copy()
    for sites, n in orders:
        funds[sites] += n
    b = A["Settlement"](replace(mesh, stock=funds, mask=mask))
    b.stock[:] = mesh.stock
    engine = A["native"]()
    ref = ctypes.byref(A["View"](*(getattr(b, f).ctypes.data for f in A["FIELDS"])))

    def service(limit):
        assert (
            engine.advance(ref, mesh.sink, mesh.bea, b.front.shape[1], reverse, limit)
            == 0
        )

    def grant(sites, n):
        script = np.asarray([v for h in sites for v in (-1 - h, n)], dtype=np.int32)
        assert (
            engine.mounted(
                ref,
                mesh.sink,
                mesh.bea,
                b.front.shape[1],
                script.ctypes.data,
                len(script),
            )
            == 0
        )
        b.progress[1] = 0

    service(-1)
    assert b.settled and b.credit.sum() == 4
    blanks = [h for sites, _ in orders[:-1:3] for h in sites]
    grant(blanks, 2)
    service(-1)
    assert b.settled and all(b.debit[h] == 1 and not b.credit[h] for h in blanks)
    waiting = {u for i, (sites, _) in enumerate(orders[:-1]) if i % 3 for u in sites}
    assert len(waiting) == 32
    # Inspect no opening label, absolute date, other reader or payload.
    # Checking between service lanes lets each grant follow its receipt.
    while True:
        active = [u for u in waiting if b.credit[u]]
        if active:
            assert all(b.credit[h] == 1 and b.debit[h] == 0 for h in active)
            grant(active, 2)
            waiting.difference_update(active)
        if b.settled:
            break
        service(1)
    assert not waiting and b.credit.sum() == 340
    assert all(b.credit[u] == 1 and not b.debit[u] for u in out)
    grant([out[q]], 1)
    service(-1)
    assert b.settled and b.stock.sum() == funds.sum()
    for x, y in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(x, y)
    assert np.array_equal(b.credit + b.debit, np.diff(b.start))
    return b


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (202, 4, 5):
        raw = decompress((HERE / f"cycle{level}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == C["HASH"][level]
        records = json.loads(raw)
        lab = L["build"](level)
        n = 0
        for turns, q in product(product("01", repeat=4), (1, 2)):
            word = "".join(turns)
            tag = "1100"
            for rev in (False, True):
                b = run(lab, tag, word, q, rev)
                sites, offsets = records["columns"][str(q)]
                assert np.flatnonzero(b.credit + b.debit).tolist() == sites
                assert b.start[sites].tolist() == offsets
                assert b.tape.tobytes().hex() == records["rows"][tag + word + str(q)][1]
                n += 1
        print(level, n, "complete tapes matched", flush=True)
