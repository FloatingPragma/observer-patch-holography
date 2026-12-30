"""One odd flight terminates in the same empty, fixed-hand receiver. Bid for its next job."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "return_meter/acquire.py"))
API = PRIOR["SURVEY"]


def trial(base, route, mode):
    hand = np.zeros_like(base.hand)
    stock = np.zeros_like(base.stock)
    mask = np.zeros_like(base.mask)
    for i, home in enumerate(route):
        for lane in (0, 1):
            u = 2*home + lane
            v = 2*route[(i+1) % len(route)] + 1-lane
            hand[u] = base.near[u].tolist().index(v)
            stock[u] = 1
    # The far end is not asked to forward a second lap.
    stock[1] = hand[1] = 0
    mask[0] = 1
    stock[0] += 1
    if mode == "blocked":
        stock[2*route[1]+1] = 0
    bank = API["Settlement"](replace(base, stock=stock, hand=hand, mask=mask)).advance()
    assert bank.settled
    pages = {str(u): bank.words(int(u)).tobytes().hex()
             for u in np.flatnonzero(bank.debit + bank.credit)}
    bank = PRIOR["reserve"](bank, {1: 2})
    named = int(bank.near[1, 0])
    assert named != base.sink
    attempts = []
    for bid in range(3):
        if bid:
            PRIOR["advance_reserved"](bank, [1], limit=0)
        old = (int(bank.debit[1]), int(bank.credit[named]))
        status = PRIOR["MOUNTED"](bank, [1])
        attempts.append([bid, status])
        if status == 0:
            assert old == (int(bank.debit[1])-1, int(bank.credit[named])-1)
            break
        assert status == 8 and old == (int(bank.debit[1]), int(bank.credit[named]))
    assert attempts[-1][1] == 0
    return dict(flight=pages, launcher=list(bank.journal(0)), target=list(bank.journal(1)), bids=attempts,
                payee=list(bank.journal(named))[-1])


def run(level):
    base = API["prepare"](level, stock=1)
    drain, = np.flatnonzero(~base.active[:base.sink:2])
    survey = API["spec"]["Survey"](level, int(drain))
    return {str(j): {mode: trial(base, [0, *ring[:0:-1]], mode) for mode in ("free", "blocked")}
            for j, (_, ring) in enumerate(survey.based()) if len(ring) % 2}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create missing archives.")
    for level in (1, 2):
        data = json.dumps(run(level), sort_keys=True, separators=(",", ":")).encode()
        dest = HERE / f"receiver{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            dest.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == data
        print("Reproduced fixed receiver on Level", level, flush=True)
