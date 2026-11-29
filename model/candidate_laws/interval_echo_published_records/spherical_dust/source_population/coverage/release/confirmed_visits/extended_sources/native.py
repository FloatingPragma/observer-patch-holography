"""Read the lifetime of ordinary emitter reports and their stored energy on six receivers."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import measure as source
from ... import transport

HERE = Path(__file__).resolve().parent
ORIGINS = np.array([0, 1, 3])
SLOTS = np.array([4, 3, 4])
FILL = np.array([0.5, 0.25, 0.125])
RECEIVERS = np.arange(6)
STEPS = 32
LENGTH = 23


def visit_probabilities(car):
    p = (np.arange(car.n)[:, None] // 12 == RECEIVERS[None, :]).astype(float)
    host = p.astype(bool)
    for _ in range(STEPS):
        adjacent = np.where(car.table[:, :, None] >= 0, p[car.table], 0).sum(axis=1)
        p = (p + adjacent / car.degree[:, None]) / 2
        p[host] = 1
    return p[12 * ORIGINS].T


def survey(car, rng, n):
    records = []
    for owner in ORIGINS:
        pos = np.full(n, 12 * owner)
        seen = np.full(n, 1 << owner)
        for _ in range(STEPS):
            port = car.table[pos, rng.integers(car.degree[pos])]
            pos = np.where(rng.integers(2, size=n).astype(bool), port, pos)
            seen |= 1 << (pos // 12)
        records.append([int(np.count_nonzero(seen & (1 << r))) for r in RECEIVERS])
    return np.asarray(records).T


def crossing(tables, n, rng, control="single"):
    tickets, write, head, _ = tables
    if not n:
        return np.empty(0, bool)
    word = rng.choice([1, 3], size=n)
    if control == "redraw":
        address = np.zeros(n, dtype=int)
    else:
        address = write[word, rng.integers(write.shape[1], size=n)] // 9
        assert np.all(abs(head[address]) == 1)
    old = rng.choice([1, 3], size=n) * (2 if control == "double" else 1)
    dest = tickets[9 * address + old, rng.integers(tickets.shape[1], size=n)]
    return dest % 9 != old


def stock(n, rng):
    return rng.binomial(SLOTS, FILL, size=(n, len(SLOTS)))


def replace(n_occupied, survival, rng):
    """Count independent departures and admissions in the measured binary slots."""
    refresh = 1 - survival
    return (
        n_occupied
        - rng.binomial(n_occupied, refresh * (1 - FILL))
        + rng.binomial(SLOTS - n_occupied, refresh * FILL)
    )


def reports(occupied, read, rng):
    return np.any(rng.binomial(occupied, read) > 0, axis=1)


def pair_histogram(read, survival, lag, n, rng):
    hist = np.zeros(4, dtype=np.int64)
    for start in range(0, n, 2**15):
        occ = stock(min(n - start, 2**15), rng)
        first = reports(occ, read, rng)
        for _ in range(lag):
            occ = replace(occ, survival, rng)
        second = reports(occ, read, rng)
        hist += np.bincount(2 * first.astype(int) + second, minlength=4)
    return hist.tolist()


def raw_first_visit(car, start, receiver, n, rng):
    pos = np.full(n, start)
    arrived = pos // 12 == receiver
    for _ in range(STEPS):
        if np.all(arrived):
            break
        nxt = car.table[pos, rng.integers(car.degree[pos])]
        pos = np.where((~arrived) & rng.integers(2, size=n).astype(bool), nxt, pos)
        arrived |= pos // 12 == receiver
    return arrived


def raw_reports(car, occupied, receiver, tables, rng):
    success = np.zeros(len(occupied), bool)
    for slot, owner in enumerate(np.repeat(ORIGINS, SLOTS)):
        ids = np.flatnonzero(occupied[:, slot] & ~success)
        for _ in range(4):
            if not len(ids):
                break
            ids = ids[raw_first_visit(car, 12 * owner, receiver, len(ids), rng)]
        if len(ids):
            success[ids[crossing(tables, len(ids), rng)]] = True
    return success


def stopping_bank(read, survival, n, rng, raw=None):
    alive = np.arange(n)
    pos = np.zeros(n, dtype=int)
    paid = np.zeros(n, bool)
    meetings = 0
    if raw is None:
        occupied = stock(n, rng)
    else:
        car, receiver, tables, control = raw
        q = np.repeat(FILL, SLOTS)
        occupied = rng.integers(8, size=(n, len(q))) < 8 * q
    for _ in range(30000):
        if not len(alive):
            break
        meetings += len(alive)
        step = rng.integers(4, size=len(alive))
        pos[alive] = (pos[alive] + (step == 0) - (step == 3).astype(int)) % LENGTH
        if raw is None:
            hit = reports(occupied, read, rng)
        else:
            hit = raw_reports(car, occupied, receiver, tables, rng)
        paid[alive[hit]] = True
        continues = ~hit & (pos[alive] != 0)
        alive = alive[continues]
        occupied = occupied[continues]
        if raw is None:
            occupied = replace(occupied, survival, rng)
        else:
            renewed = crossing(tables, occupied.size, rng, control).reshape(
                occupied.shape
            )
            occupied = np.where(
                renewed, rng.integers(8, size=occupied.shape) < 8 * q, occupied
            )
    assert not len(alive)
    return int(paid.sum()), meetings


def phase_records(paid, n, line, blank, rng):
    # Each bank receives the same storage decision; it makes one terminal clock read.
    return [
        dict(
            quiet_dark=int(rng.binomial(n - paid, b)),
            paid_dark=int(rng.binomial(paid, e)),
        )
        for e, b in zip(line, blank, strict=True)
    ]


def run():
    rng = np.random.default_rng(19150236)
    car = transport.federation(0)
    tables = source.clock.native()
    assert (
        len(source.clock.ring(1)[0]) == 2 * LENGTH
        or len(source.clock.ring(0)[0]) == 2 * LENGTH
    )
    line, blank = source.material_readout()
    p = visit_probabilities(car)
    shots = 2**18
    ordinary = survey(car, rng, shots)
    caln = 2**19
    stock_reads = [
        int(np.count_nonzero(rng.integers(8, size=caln) < 8 * q)) for q in FILL
    ]
    crossings = {
        k: int(crossing(tables, caln, rng, k).sum())
        for k in ("redraw", "single", "double")
    }
    alpha = float(
        next(v for i, v in enumerate(tables[-1][1]) if abs(tables[2][i]) == 1)
    )
    assert alpha == 0.25
    # Only a confirmed report from one named emitter can trigger this receiver.
    single_report = alpha * p**4
    one_shots = 2**20
    single = [
        int(reports(stock(one_shots, rng), read, rng).sum()) for read in single_report
    ]
    panels = {}
    for control, survival in (("redraw", 0.0), ("single", 1 - alpha), ("double", 1.0)):
        pairs = {
            str(lag): pair_histogram(single_report[0], survival, lag, 2**21, rng)
            for lag in (1, 2, 4)
        }
        if control == "single":
            # Off-source control uses the same slots and retention service with a double survey probe.
            quiet = pair_histogram(np.zeros(3), survival, 2, 2**15, rng)
        else:
            quiet = None
        returns = []
        n = 2**16
        for r, read in enumerate(single_report):
            paid, appointments = stopping_bank(read, survival, n, rng)
            returns.append(
                dict(
                    receiver=r,
                    enrolled=n,
                    paid=paid,
                    appointments=appointments,
                    phase=phase_records(paid, n, line, blank, rng),
                )
            )
        panels[control] = dict(pairs=pairs, returns=returns)
        if quiet is not None:
            panels[control]["double_report_control"] = quiet
    n = 2**14
    receiver = 1
    paid, appointments = stopping_bank(
        single_report[receiver], 0.75, n, rng, raw=(car, receiver, tables, "single")
    )
    joined = dict(
        receiver=receiver,
        enrolled=n,
        paid=paid,
        appointments=appointments,
        phase=phase_records(paid, n, line, blank, rng),
    )
    return dict(
        owners=car.cells,
        starts=(12 * ORIGINS).tolist(),
        receivers=RECEIVERS.tolist(),
        slots=SLOTS.tolist(),
        survey_steps=STEPS,
        clock_half_length=LENGTH,
        ordinary=dict(per_site=shots, hits=ordinary.tolist()),
        stock=dict(per_site=caln, filled=stock_reads),
        native_contact=dict(enrolled=caln, crossed=crossings),
        one_appointment=dict(enrolled=one_shots, paid=single),
        pairs_order=["quiet quiet", "quiet paid", "paid quiet", "paid paid"],
        arms=panels,
        joined=joined,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    p = HERE / "records.json"
    if args.write:
        p.write_text(json.dumps(result, indent=1) + "\n")
    else:
        assert result == json.loads(p.read_bytes())
    print("Native return, renewal and phase cohorts", result["joined"])
