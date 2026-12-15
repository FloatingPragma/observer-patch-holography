"""Both observer banks and controls on the preparation, feed and middle electric branch."""

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..balanced_tip.contact import Tip
from ..pair_guide import plan
from ..port_crossings import occupied
from ..port_motion import exterior, handover
from . import bank, kick, meters, reader


def detune(h):
    """Move the middle bias from the third to the second port at fixed setting one."""
    branches = [Tip(np.arange(2), 1, 1, j) for j in (3, 2)]
    before, after = [t.delta.sum() for t in branches]
    changed = h.copy()
    changed[36:48, 36:48] += np.eye(12)*(after-before)/PHASE_DENOMINATOR
    return changed


def run():
    rng = np.random.default_rng(reader.SEED)
    law = occupied.Launch()
    signals = [law.emit(n)[1] for n in plan.LOADS]
    rows = []
    terminals = []
    for side in range(2):
        device = bank.Bank(side)
        h = device.h
        for n, emitted in zip(plan.LOADS, signals, strict=True):
            raw, flags = device.inputs(emitted, law)
            x, y, admission = bank.admit(h, device.x, raw)
            result = kick.compare(h, x, y, rng)
            terminals.append((device, x, y, raw))
            rows.append(dict(side=side, drop=n, emission=float(np.linalg.norm(emitted)**2),
                             ramp=device.record, selection=flags, admit=admission, motion=result))

    # The intercept, gains and forecasts are determined before any terminal measurements.
    cal = plan.calibrate()
    ref = exterior.reference(rng)
    for row, (device, x, y, raw) in zip(rows, terminals, strict=True):
        h = device.h
        p = meters.instruments(device.links)
        row.update(work=meters.work(p, x, y, rng, cal),
                   probe=meters.probe(x, y, device.side, rng, ref["unit"]),
                   donor=handover.work(device.links, raw, rng, cal),
                   clock=handover.delay(h[:24, :24], raw, cal["unit"], rng))
        if row["drop"] == 162:
            changed = detune(h)
            # Change the standing middle branch on an independent replica.
            other, ramp = bank.background(changed)
            a, b, bill = bank.admit(changed, other, raw)
            trial = kick.observe(changed, a, b, rng, reader.RESERVE, 2*np.pi/3, reader.STOPS)
            row["controls"] = dict(quick=bank.background(h, 128)[1], altered=ramp, bill=bill,
                                   test=trial, reversed=bank.admit(h, device.x, raw, -1)[2],
                                   one_sided=bank.admit(h, device.x, raw, 0)[2])
    return dict(trials=reader.TRIALS, seed=reader.SEED, times=reader.TIMES, stops=reader.STOPS,
                error=reader.ERROR, radius=reader.RADIUS, neutral=cal["gain"], unit=cal["unit"],
                reference=ref, rows=rows)
