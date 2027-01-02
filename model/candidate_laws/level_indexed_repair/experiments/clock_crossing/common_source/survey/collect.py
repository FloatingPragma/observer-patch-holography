"""Continue the calibrated banks and check six paired registrations on exact replicas."""

import argparse
from dataclasses import replace
import json
import lzma
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calibrate.py"))
LAB = C["LAB"]
PAIRS = ((6, 21), (6, 13), (6, 29), (32, 21), (32, 3), (32, 11))


def register(a, even, odd):
    """As in returns/mount.py, move both lanes and retain physical labels."""
    f = np.arange(a.sink+1, dtype=np.int32)
    f[[0, 1, even, even+1]] = [even, even+1, 0, 1]
    names = a.names.copy()
    names[0], names[even//2] = names[even//2], names[0]
    p = a.priority[f]
    b = replace(a, names=names, near=f[a.near[f]], priority=np.where(p < 0, -1, f[p]),
                stock=a.stock[f], mask=a.mask[f], hand=a.hand[f], active=a.active[f],
                sources=f[a.sources].tolist(), bea=int(f[odd]))
    ids = list(map(int, f[:38]))
    assert ids[even] == 0 and b.bea == ids[odd]
    assert all(a.address(u) == b.address(i) for u, i in enumerate(ids))
    return b, ids


def measured(words):
    return sum((x & 7) >= 3 for x in words)


def paired(seed, flip, reverse, base, plan, pulses, even, odd):
    _, a = C["equip"](seed, flip)
    b, ids = register(a, even, odd)
    cold = LAB["Settlement"](b).advance(reverse=reverse)
    assert cold.settled and (cold.stock[:38] == 1).all()
    assert [cold.words(i).tobytes().hex() for i in ids] == base["opening"]["tape"]
    bank, purchase = C["stage"](cold, C["INPUT"], reverse, ids)
    assert purchase["tape"] == base["purchase"]["tape"]
    reports = []
    for trial, pulse in zip(plan, pulses, strict=True):
        readers = (ids[even], ids[odd])
        cuts = [measured(bank.words(i).tobytes()) for i in readers]
        bank, actual = C["stage"](bank, trial["grants"], reverse, ids)
        assert actual["tape"] == pulse["tape"]
        rows = []
        for slot, i in enumerate(readers):
            # The journal's latestForeignCredit column for this purchase.
            # Only the two designated readers have this observation.
            stop = measured(bank.words(i).tobytes())
            rows.append(bank.front[slot, cuts[slot]:stop].tolist())
        reports.append(dict(cuts=cuts, columns=rows, digest=actual["digest"]))
    return dict(pair=[even, odd], reports=reports)


def collect(seed, flip, reverse, base, plan):
    bank, case = C["start"](seed, flip, reverse)
    assert case == base
    pulses = []
    for trial in plan:
        bank, pulse = C["stage"](bank, trial["grants"], reverse, C["WORKERS"])
        pulses.append(pulse)
    readers = [paired(seed, flip, reverse, base, plan, pulses, *pair) for pair in PAIRS]
    return dict(seed=seed, flip=flip, pulses=pulses, readers=readers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    bases = json.loads(lzma.decompress((HERE / "calibration.json.xz").read_bytes()))
    plan = json.loads(lzma.decompress((HERE / "forecast.json.xz").read_bytes()))["pulses"]
    data = []
    for (seed, flip), base in zip(C["SETTINGS"], bases, strict=True):
        item = collect(seed, flip, False, base, plan)
        assert item == collect(seed, flip, True, base, plan)
        data.append(item)
        print(seed, flip, len(item["readers"]), flush=True)
    C["save"]("signals", data, args.record)
