"""Independently buy the next job on cuts of ordinary single-surplus histories."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
RAW = PI / "propagation/ordinary_front/single_issue/unprepared"
WORK = run_path(str(RAW.parent.parent / "work/acquire.py"))
CORE = run_path(str(HERE.parent.parent / "small_charge/acquire.py"))["sphere"]
SELECTED = (
    (1490, 1241, 8),
    (1481, 511, 6),
    (1486, 548, 10),
    (1480, 776, 6),
    (1487, 0, 9),
)


def price(bank, u):
    probe = deepcopy(bank)
    paid = WORK["pay"](probe, u)
    price = 0
    if paid is None:
        CORE.advance_reserved(probe, [u], limit=0)
        paid = WORK["pay"](probe, u)
        price = 1
    assert paid
    return [price, paid]


def trial(seed, start, n, entry):
    op = WORK["prepare"](202, seed=seed)
    ids = {
        str(2 * int(h) + lane): 2 * j + lane
        for j, h in enumerate(op.names)
        for lane in (0, 1)
    }
    tail = entry["lastWalk"]
    path = [ids[t[0]] for t in tail[start : start + n + 1]]
    sites = sorted(set(path))
    bank = CORE.reserve(WORK["Settlement"](op), sites)
    bank.advance(limit=entry["firstCut"])
    assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [ids[tail[0][0]]]

    def panel(b, us):
        return {u: price(b, u) for u in sorted(us)}

    result = {}
    for j in range(start + n + 1):
        u = ids[tail[j][0]]
        if j >= start:
            assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [u]
            assert np.all(bank.stock[:-1][op.active[:-1]] >= 1) and bank.stock[u] == 2
            if j == start:
                quiet = WORK["Settlement"](
                    replace(
                        op,
                        stock=op.active.astype(op.stock.dtype),
                        hand=bank.hand.copy(),
                    )
                ).advance()
                assert (
                    quiet.settled and not quiet.credit.any() and not quiet.debit.any()
                )
                base = panel(CORE.reserve(quiet, sites), sites)
            use = sites if j in (start, start + n) else {u, ids[tail[j - 1][0]]}
            result[j - start] = panel(bank, use)
            if j == start + n:
                break
        before = int(bank.debit[u])
        while int(bank.debit[u]) == before:
            bank.advance(limit=1)
        _, vf, sent, received, issued, credited = tail[j]
        v = ids[vf]
        assert [
            int(bank.words(u)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[u]),
            int(bank.credit[v]),
        ] == [sent, received, issued, credited]
    return dict(start=start, path=path, quiet=base, cuts=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = json.loads(gzip.decompress((RAW / "seeds202.json.gz").read_bytes()))
    data = {s: trial(s, j, n, raw[str(s)]) for s, j, n in SELECTED}
    encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(encoded, mtime=0))
    assert json.loads(gzip.decompress(dest.read_bytes())) == json.loads(encoded)
    print(
        "Replayed both signed flights and three dark controls; paid next-door jobs and compared quiet copies."
    )
