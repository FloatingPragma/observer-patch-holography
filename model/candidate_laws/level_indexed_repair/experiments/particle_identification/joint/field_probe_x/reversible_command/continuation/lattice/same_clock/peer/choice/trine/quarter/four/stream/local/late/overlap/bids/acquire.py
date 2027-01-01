"""Buy three jobs on held copies at two specified local signals."""

import ctypes
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
H = run_path(str(BASE / "held.py"))
PARTICLE = next(p for p in BASE.parents if p.name == "particle_identification")
M = run_path(str(PARTICLE / "energy/rest_pair/optical_x/mobile_meter/acquire.py"))
L = run_path(str(HERE / "read.py"))
IDS = {u: u for u in H["IDS"]}


def price(b, u):
    cp = M["clone"](b, IDS, space=8, roster=IDS)
    cp.front = np.pad(cp.front, ((0, 0), (0, 8)))
    lab = M["Lab"](cp, IDS)
    offset = cp.credit + cp.debit
    request = np.array([u], dtype=np.int32)
    bids = []
    for _ in range(3):
        # mounted returns 8 before any change for an unfunded request.
        rc = lab.engine.mounted(
            ctypes.byref(lab.view),
            cp.a.sink,
            cp.a.bea,
            cp.front.shape[1],
            request.ctypes.data,
            1,
        )
        assert rc in (0, 8)
        bids.append(int(rc == 8))
        if rc:
            lab.funds(u, 1)
            lab.command([u])
    assert cp.stock[u] == 1 and cp.hand[u] == b.hand[u]
    return dict(bids=bids, pages=lab.pages(offset))


def observe(rev, reverse, archive, stops):
    base = H["fresh"](rev, reverse)
    b = H["OPS"]["reserve"](base, {0: H["PAID"]})
    H["OPS"]["advance_reserved"](b, {0: H["PAID"]}, limit=0)
    old = base.credit + base.debit
    result = []
    for g, u in sorted(stops):
        # Advance to previously located cuts. Identify each cut again below
        # using the buyer's local book. The traversal supplies no duration.
        while b.debit[0] - base.debit[0] < 3 * g:
            gap = 3 * g - int(b.debit[0] - base.debit[0])
            b.advance(limit=max(1, 2 * (gap // 3) - 1), reverse=reverse)
            assert not b.settled
        assert b.debit[0] - base.debit[0] == 3 * g
        prefix = b.words(u)[old[u] :].tobytes()
        slices = L["intakes"](prefix, None)
        assert len(slices) == g
        if g:
            assert prefix[-1] >= 3
        result.append(dict(u=u, group=g, cut=len(prefix), **price(b, u)))
    b.advance(reverse=reverse)
    assert b.settled
    assert [b.words(u)[old[u] :].tobytes().hex() for u in IDS] == archive["words"]
    return result


def main():
    held = json.loads(decompress((BASE / "held.json.gz").read_bytes()))
    scans = []
    for rev in (False, True):
        trial = held[rev][0]
        marks = L["signals"](trial)
        stops = L["tests"](marks)
        result = observe(rev, False, trial, stops)
        assert observe(rev, True, trial, stops) == result
        scans.append(result)
        print("Verified", len(result), "purchases at priority", rev, flush=True)
    raw = json.dumps(scans, indent=2, sort_keys=True) + "\n"
    file = HERE / "bills.json"
    if sys.argv[1:]:
        with file.open("x") as f:
            f.write(raw)
    assert raw == file.read_text()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
