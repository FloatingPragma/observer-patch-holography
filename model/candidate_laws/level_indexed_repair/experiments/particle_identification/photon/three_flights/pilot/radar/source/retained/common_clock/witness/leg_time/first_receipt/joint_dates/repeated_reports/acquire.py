"""Time a paid series of acknowledgements on the two original twin-report guides."""

from collections import defaultdict
from pathlib import Path
import argparse
import gzip
import json
from runpy import run_path

A, B = 417, 160
KEYS = ("-1/4/1/1603", "-1/4/2/189")


def record(service, base, loc, pilots, rounds, delay, live, start):
    rig, chart, advance = service["A"], service["chart"], service["advance"]
    motors = set(pilots.values())
    launch = loc[1950]
    motor_cost = {
        loc[u]: 1 + 3 * rig["PERIODS"] - int(base.stock[loc[u]]) for u in motors
    }
    budget = motor_cost | {
        launch: 2,
        loc[A]: 3 * (1 + rounds),
        loc[B]: 3 * (1 + rounds),
    }
    bank = rig["reserve"](base, budget)
    advance(bank, motor_cost | {launch: int(live)}, limit=0)
    ticks = dict.fromkeys(motors, 0)
    prefix = {u: int(base.credit[i] + base.debit[i]) for u, i in loc.items()}
    pending = {}
    original = set()
    jobs = []
    next_step = 0
    reply_after = {}
    extra = defaultdict(list)

    def book(home, job):
        assert home not in pending and bank.stock[loc[home]] == 1
        advance(bank, {loc[home]: 3}, limit=0)
        pending[home] = job

    while not bank.settled:
        for home in (A, B):
            if home not in original and ticks[pilots[home]] >= 12:
                book(home, "original")
                original.add(home)
        sender = (A, B)[next_step % 2]
        if next_step < 2 * rounds and sender not in pending:
            ready = (
                ticks[pilots[A]] >= start
                if next_step == 0
                else (
                    next_step in reply_after
                    and ticks[pilots[sender]] >= reply_after[next_step]
                )
            )
            if ready:
                book(sender, next_step)
        park = (
            max(0, int(bank.stock[launch]) - 1)
            if (ticks[1945] < 2 or bank.debit[launch] > base.debit[launch])
            else 0
        )
        bank.stock[launch] -= park
        bank.stock[bank.a.sink] += park
        before = bank.debit.copy()
        stamps = bank.credit + bank.debit
        advance(bank, limit=1)
        bank.stock[launch] += park
        bank.stock[bank.a.sink] -= park

        for motor in motors:
            ix = loc[motor]
            issues = int(bank.debit[ix] - before[ix])
            if issues:
                assert issues == 3
                ticks[motor] += 1
                for payee in chart(motor):
                    bank.stock[loc[payee]] -= 1
                    bank.stock[bank.a.sink] += 1
        for home, job in list(pending.items()):
            ix = loc[home]
            issues = int(bank.debit[ix] - before[ix])
            if issues == 0:
                continue
            assert issues == 3
            words = bank.words(ix)[stamps[ix] :]
            issued = [
                (int(stamps[ix]) + j - prefix[home], chart(home)[word % 8])
                for j, word in enumerate(words)
                if word % 8 < 3
            ]
            assert len(issued) == 3 and set(v for _, v in issued) == set(chart(home))
            tickets = []
            for stamp, payee in issued:
                other = loc[payee]
                slot = list(bank.priority[other]).index(ix)
                entries = [
                    int(stamps[other]) + j - prefix[payee]
                    for j, word in enumerate(bank.words(other)[stamps[other] :])
                    if word % 8 == 3 + slot
                ]
                assert len(entries) == 1
                tickets.append([[home, stamp], [payee, entries[0]]])
                if job != "original":
                    extra[str(home)].append(stamp)
                    extra[str(payee)].append(entries[0])
                bank.stock[other] -= 1
                bank.stock[bank.a.sink] += 1
            jobs.append([job, home, tickets])
            if job != "original":
                assert next_step == job
                next_step += 1
                target = B if home == A else A
                assert any(r[0] == target for _, r in tickets)
                (recv,) = (r[1] for _, r in tickets if r[0] == target)
                station = loc[target]
                pilot_word = 3 + list(bank.priority[station]).index(loc[pilots[target]])
                receipt_count = sum(
                    word % 8 == pilot_word
                    for word in bank.words(station)[
                        prefix[target] : prefix[target] + recv + 1
                    ]
                )
                # The A20 pilot read the whole committed inlet batch. The
                # A3 apparatus counts strictly up to the bought receipt.
                call_date = ticks[pilots[target]] if start == 20 else receipt_count
                reply_after[next_step] = call_date + (delay if target == B else 0)
            del pending[home]
        assert bank.stock.min() >= 0
    assert original == {A, B} and next_step == 2 * rounds and not pending
    assert set(ticks.values()) == {36}
    raw = rig["TURN"]["increments"](rig["pages"](base, loc), rig["pages"](bank, loc))
    return dict(
        raw=raw, extra={h: sorted(indices) for h, indices in extra.items()}, jobs=jobs
    )


def acquire(first, width, start):
    model = run_path(str(first / "acquire.py"))
    family = model["S"]
    phase = family["S"]["read"]["load"](first.parents[1] / "phase.json.gz")
    result = {}
    for short, bank, loc, *_ in model["A"]["openings"](width, -1):
        key = "-1/" + short
        if key not in KEYS:
            continue
        result[key] = {}
        path = family["S"]["read"]["free_path"](phase[key]["bare"], 1950)
        for ink in (0, 3):
            base, pilots = family["arrange"](bank, loc, path, "normal", ink)
            for live in (0, 1):
                short_train = 3 if start == 3 else 4
                for rounds, delay in (
                    (0, 0),
                    (short_train, 0),
                    (8, 0),
                    (short_train, 2),
                ):
                    result[key][f"{ink}/{live}/{rounds}/{delay}"] = record(
                        family, base, loc, pilots, rounds, delay, live, start
                    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("first_receipt", type=Path, nargs="?", default=Path(__file__).resolve().parents[2])
    parser.add_argument("--width", type=int, required=True, choices=(3, 4))
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--start", type=int, choices=(3, 20), default=3)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions.")
    data = acquire(args.first_receipt.resolve(), args.width, args.start)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    archive = Path(__file__).with_name(
        "early_rounds.json.gz" if args.start == 3 else "rounds.json.gz"
    )
    if args.write:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print(sum(len(rows) for rows in data.values()), "exposures reproduced")
