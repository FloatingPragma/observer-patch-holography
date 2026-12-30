"""Clock every relay on the same release. Preserve the ordinary signed control."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys
from random import Random
import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[1] / "survey.py"))
A = S["A"]
chart = A["P"]["chart"]
advance = A["advance"]
PERIODS = A["PERIODS"]


def arrange(bank, loc, path, order, ink=0):
    motors = {}
    priority = bank.priority.copy()
    for u in path[:-1]:
        (m,) = set(chart(u)) - set(path)
        motors[u] = m
        if u != 1950 and order != "normal":
            row = list(priority[loc[u]])
            row.remove(loc[m])
            row.insert(0 if order == "first" else 2, loc[m])
            priority[loc[u]] = row
    assert motors[1950] == 1945 and motors[417] == 422
    # Restore the starting stores before the two possible preparatory
    # discharges at 164. Both discharges are collected at their recipients.
    stock = bank.stock.copy()
    n = int(bank.debit[loc[164]])
    assert n in (0, 2) and bank.debit.sum() == n
    stock[bank.a.sink] -= n
    assert stock.min() >= 0
    labels = bank.a.mask.copy()
    labels[loc[1950]] = ink & 1
    labels[loc[1947]] = ink & 2
    opening = replace(bank.a, priority=priority, stock=stock, mask=labels)
    base = A["P"]["Settlement"](opening).advance()
    for _ in range(n):
        base = A["TURN"]["discharge"](base, loc, 164)
    assert np.array_equal(base.stock, bank.stock) and np.array_equal(
        base.hand, bank.hand
    )
    if order == "normal":
        assert A["pages"](base, loc) == A["pages"](bank, loc)
    return base, motors


def expose(bank, loc, pilots, launch, waits, reverse=False, live=True):
    start = loc[1950]
    motors = set(pilots.values())
    grants = {loc[m]: 1 + 3 * PERIODS - int(bank.stock[loc[m]]) for m in motors}
    trial = A["reserve"](bank, {**grants, start: 2})
    grants[start] = int(live)
    advance(trial, grants, limit=0)
    counts = {m: 0 for m in motors}
    arrivals = {}
    while not trial.settled:
        parked = {}
        if counts[1945] < launch or trial.debit[start] > bank.debit[start]:
            parked[start] = max(0, int(trial.stock[start]) - 1)
        for u, arrival in arrivals.items():
            if counts[pilots[u]] < arrival + waits[u]:
                parked[loc[u]] = max(0, int(trial.stock[loc[u]]) - 1)
        for u, n in parked.items():
            trial.stock[u] -= n
            trial.stock[trial.a.sink] += n
        before = trial.debit.copy()
        advance(trial, limit=1, reverse=reverse)
        for u, n in parked.items():
            trial.stock[u] += n
            trial.stock[trial.a.sink] -= n
        for motor in motors:
            n = trial.debit[loc[motor]] - before[loc[motor]]
            if n:
                assert n == 3
                counts[motor] += 1
                for u in chart(motor):
                    trial.stock[loc[u]] -= 1
                    trial.stock[trial.a.sink] += 1
        assert trial.stock.min() >= 0
        for u in waits:
            ticks = counts[pilots[u]]
            if trial.credit[loc[u]] - bank.credit[loc[u]] > ticks:
                arrivals.setdefault(u, ticks)
    assert arrivals.keys() == waits.keys()
    assert set(counts.values()) == {PERIODS}
    assert trial.stock.sum() == bank.stock.sum() + sum(grants.values())
    return A["TURN"]["increments"](A["pages"](bank, loc), A["pages"](trial, loc))


def acquire(width, locate):
    draw = Random(20261230)
    data = {}
    phase = S["read"]["load"](HERE.parent / "phase.json.gz")
    for sense in (1, -1):
        for key, bank, loc, _, _ in A["openings"](width, sense):
            name = f"{sense}/{key}"
            bare = phase[name]["bare"]
            assert A["pulse"](bank, loc, 0, True) == bare
            path = S["read"]["free_path"](bare, 1950)
            if path[-1] != 1950:
                continue
            data[name] = {}
            for order in ("normal", "first", "last"):
                base, pilots = arrange(bank, loc, path, order)
                if not locate:
                    data[name][order] = {
                        f"{launch}/{wait}": expose(
                            base, loc, pilots, launch, {417: wait}
                        )
                        for launch in (2, 5)
                        for wait in (0, 2)
                    }
                else:
                    trials = []
                    for spans in ([], [4], [1, 3], [1, 1, 2]):
                        holds = dict(
                            zip(draw.sample(path[1:-1], len(spans)), spans, strict=True)
                        )
                        experiment = expose(base, loc, pilots, 5, holds)
                        assert experiment == expose(base, loc, pilots, 5, holds, True)
                        trials.append(dict(pages=experiment, key=holds))
                    draw.shuffle(trials)
                    data[name][order] = trials
    return data


if __name__ == "__main__":
    locate = "--locate" in sys.argv
    if locate:
        sys.argv.remove("--locate")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    data = acquire(3, locate)
    assert data == acquire(4, locate)
    A["archive"]("locate" if locate else "service", data, HERE)
