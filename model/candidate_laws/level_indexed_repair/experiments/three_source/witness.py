"""Reacquire the local books of the two display preparations and a serial release."""

import argparse
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import (
    SOURCES,
    advance_reserved,
    cold_bank,
    paying_sides,
    read_exposure,
    readers,
    reserve,
    settle,
)


def collect(arm):
    seed = arm["seed"]
    cold = cold_bank(seed)
    assert cold.fingerprint() == arm["cold"]
    outlets, sides = readers(cold)
    i, j = arm["witness"]["grantsBefore"]
    start = settle(cold, {0: i, 1: j})
    all_arms = []
    for mask in range(8):
        grant = [u for k, u in enumerate(SOURCES) if mask & (1 << k)]
        run = settle(start, grant)
        counts, books = read_exposure(start, run, outlets, sides, True)
        all_arms.append(dict(mask=mask, counts=counts, books=books))
    serial = []
    for order in [(0, 1, 8), (1, 0, 8), (8, 1, 0)]:
        run = reserve(start, order)
        stages = []
        cut = [int(start.credit[u] + start.debit[u]) for u in outlets]
        for src in order:
            assert run.settled
            meter = int(run.credit[src])
            v = int(run.debit[src] + run.credit[src])
            advance_reserved(run, [src])
            assert run.settled
            payment = []
            for k, (u, side) in enumerate(zip(outlets, sides)):
                ops = run.words(u)[cut[k] :] & 7
                if np.any(ops == side):
                    assert np.count_nonzero(ops == side) == 1
                    idx = int(np.flatnonzero(ops == side)[0])
                    payment.append(
                        dict(
                            site=int(u),
                            entry=cut[k] + idx + 1,
                            credit=int(
                                run.credit[u] - np.count_nonzero(ops[idx + 1 :] >= 3)
                            ),
                            ordinal=int(run.sent[u, side]),
                        )
                    )
                cut[k] += len(ops)
            assert len(payment) == 1
            stages.append(
                dict(
                    source=src, admissionEntry=v, admissionCredit=meter, exit=payment[0]
                )
            )
        counts, books = read_exposure(start, run, outlets, sides)
        assert counts == all_arms[7]["counts"]
        serial.append(dict(steps=stages, counts=counts))
    clock_control = json.loads((HERE / "probe-readings.json").read_text())[
        "sourceCredits"
    ]
    (phase,) = [v for v in clock_control["previousCollision"] if v[0] == seed]
    origin = settle(cold, {0: phase[1], 1: phase[2]})
    bank = reserve(origin, {0: 16})
    increments = []
    for _ in range(16):
        prior = int(bank.credit[0])
        advance_reserved(bank, [0])
        increments.append(int(bank.credit[0]) - prior)
    outputs = [
        read_exposure(bank, settle(bank, plan), outlets, sides)[0]
        for plan in [(0, 0, 1, 8), (0, 1, 1, 8)]
    ]
    return dict(
        collisionControl=dict(phase=phase, clockIncrements=increments, after16=outputs),
        seed=seed,
        phase=[i, j],
        openingSides=paying_sides(start),
        exposures=all_arms,
        serial=serial,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    arms = json.loads((HERE / "readings.json").read_text())["arms"]
    content = json.dumps([collect(a) for a in arms], indent=2) + "\n"
    path = HERE / "books.json"
    if args.record:
        path.write_text(content)
    else:
        assert content == path.read_text()
    print(
        "Reproduced sixteen native joint/solo/blank preparations and six serial controls."
    )
