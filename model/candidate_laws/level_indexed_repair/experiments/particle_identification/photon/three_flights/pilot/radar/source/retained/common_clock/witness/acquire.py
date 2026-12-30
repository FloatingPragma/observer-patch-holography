"""Interleave three local gate settings with the original freely carried signal."""

from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
MOTORS = (*A["PILOTS"].values(), 1932)


def expose(
    bank,
    loc,
    delay,
    pause,
    begin,
    report,
    second_pause=None,
    phase_payer=2021,
    launch=2,
):
    # A motor sends one payment to each neighbour per sweep. Pilots are
    # collected at reception, except the one that buys the witness message.
    closing = second_pause is not None
    motors = (*MOTORS, phase_payer) if closing else MOTORS
    grants = {loc[1950]: 3 if closing else 1}
    for h in motors:
        grants[loc[h]] = 1 + 3 * A["PERIODS"] - int(bank.stock[loc[h]])
    trial = A["reserve"](bank, {**grants, loc[1950]: grants[loc[1950]] + 1})
    advance = A["advance"]
    advance(trial, grants, limit=0)
    before = A["pages"](bank, loc)
    ticks = {h: 0 for h in motors}
    relay_arrival = mirror_arrival = None
    while not trial.settled:
        holds = {}
        origin = loc[1950]
        emitted = int(trial.debit[origin] - bank.debit[origin])
        returned = trial.credit[origin] - bank.credit[origin] > ticks[1945]
        holds[1950] = 1
        if ticks[1945] >= launch and not emitted:
            holds[1950] = 2
        if closing and emitted == 1 and returned:
            holds[1950] = 4
        if closing and begin <= ticks[phase_payer] < begin + second_pause:
            holds[1930] = 1
        if begin <= ticks[1932] < begin + pause:
            holds[1945] = 1
        if mirror_arrival is not None and ticks[422] < mirror_arrival + delay:
            holds[417] = 1
        parked = {}
        for h, cap in holds.items():
            i = loc[h]
            parked[i] = max(0, int(trial.stock[i]) - cap)
            trial.stock[i] -= parked[i]
            trial.stock[trial.a.sink] += parked[i]
        debits = trial.debit.copy()
        advance(trial, limit=1)
        for i, amount in parked.items():
            trial.stock[i] += amount
            trial.stock[trial.a.sink] -= amount
        if closing and emitted == 1 and trial.debit[origin] - debits[origin] == 3:
            # Two spill contacts accompany the 1947 closing payment.
            for h in (1949, 1945):
                trial.stock[loc[h]] -= 1
                trial.stock[trial.a.sink] += 1
        for h in motors:
            n = int(trial.debit[loc[h]] - debits[loc[h]])
            if not n:
                continue
            assert n == 3
            ticks[h] += 1
            for receiver in A["P"]["chart"](h):
                # After the launch has passed, 1947 can let a single
                # incoming pilot unit fund the next ordinary job.
                if (
                    receiver == 1947
                    and report
                    and relay_arrival is not None
                    and ticks[1930] == relay_arrival + report
                ):
                    continue
                trial.stock[loc[receiver]] -= 1
                trial.stock[trial.a.sink] += 1
        for target, motor in ((417, 422), (1947, 1930)):
            i = loc[target]
            if trial.credit[i] - bank.credit[i] > ticks[motor]:
                if target == 417 and mirror_arrival is None:
                    mirror_arrival = ticks[motor]
                if target == 1947 and relay_arrival is None:
                    relay_arrival = ticks[motor]
    assert set(ticks.values()) == {A["PERIODS"]}
    assert trial.stock.sum() == bank.stock.sum() + sum(grants.values())
    return A["TURN"]["increments"](before, A["pages"](trial, loc))


def acquire(width, closing):
    settings = [
        (delay, pause, 6, report)
        for delay, pause, report in product(range(3), range(3), (0, 8))
    ]
    settings.extend((1, pause, 14, report) for pause in (0, 1) for report in (8, 16))
    books = {}
    for key, bank, loc, _, _ in A["openings"](width):
        _, mask, target = map(int, key.split("/"))
        active = mask & (1 << A["STORES"].index(target))
        if closing:
            controls = (
                product(range(3), range(4), range(4))
                if active
                else [(0, 0, 0), (2, 3, 3)]
            )
            books[key] = {
                f"{d}/{p}/{q}": expose(bank, loc, d, p, 14, 0, q)
                for d, p, q in controls
            }
        elif active:
            books[key] = {
                "/".join(map(str, setting)): expose(bank, loc, *setting)
                for setting in settings
            }
    return books


if __name__ == "__main__":
    closing = "--closing" in sys.argv
    if closing:
        sys.argv.remove("--closing")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    result = acquire(2, closing)
    assert result == acquire(3, closing)
    A["archive"]("closing" if closing else "witness", result, HERE)
