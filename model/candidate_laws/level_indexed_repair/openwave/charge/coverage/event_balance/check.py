"""Check two charge assignments on every payment of four recorded source cycles."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COVERAGE = HERE.parent
CANDIDATE = COVERAGE.parents[2]
PROGRAMS = ("cycle0", "cycle1", "twoStandards1", "mixedCycle")


def meter(near):
    """Assign terminal values, solve for stock values, and calibrate the three doors."""
    size = len(near)
    # Per-payment units: (5A - 4B)/108 is the cycle reading after 162 repeats.
    boundary = {
        i: Fraction(15, 2) if i % 2 == 0 else Fraction(-6) for i in range(32, 38)
    }
    assert {
        (i, d, v) for i, row in enumerate(near) for d, v in enumerate(row) if v >= size
    } == {(i, 1, 40) for i in boundary}
    matrix = [
        [Fraction(3 * (i == j) - row.count(j)) for j in range(size)]
        for i, row in enumerate(near)
    ]
    rhs = [
        sum(v >= size for v in row) * boundary.get(i, 0) for i, row in enumerate(near)
    ]
    price_reader = (
        CANDIDATE
        / "experiments/particle_identification/photon/static_response/target_work/read.py"
    )
    solve = run_path(str(price_reader))["solve"]
    stock = solve(matrix, rhs)
    offsets = []
    for payer, row in enumerate(near):
        table = [Fraction(0)]
        for payee in row:
            arrival = stock[payee] if payee < size else boundary[payer]
            table.append(table[-1] + stock[payer] - arrival)
        assert table.pop() == 0
        offsets.append(table)
    return boundary, stock, offsets


def check():
    start, near, priority = run_path(str(COVERAGE / "explore.py"))["survey"]()
    boundary, stock, offsets = meter(near)
    assert tuple(stock[:2]) == (1, Fraction(1, 2))
    raw = json.loads(gzip.decompress((COVERAGE / "books.json.gz").read_bytes()))
    schedules = json.loads((COVERAGE / "readings.json").read_bytes())["challenges"]
    programs = {}
    for name in PROGRAMS:
        launchers = schedules[name][0]
        records = raw[name + "/0"]["prepTickets"]
        assert len(records) == len(near)
        tapes = [deque(bytes.fromhex(tape)) for tape in records]
        doors = list(start)
        changes, exits = Counter(), Counter()
        payments = 0
        for source in launchers:
            payer = source
            residual = Fraction(0)
            while True:
                issue = tapes[payer].popleft()
                door = issue & 7
                assert door == doors[payer]
                payee = near[payer][door]
                doors[payer] = (door + 1) % 3
                step = offsets[payer][doors[payer]] - offsets[payer][door]
                if payee == 40:
                    # This collector sends no receipt. Its working neighbour logs the exit.
                    arrival = boundary[payer]
                    exits[payer] += 1
                else:
                    receipt = tapes[payee].popleft()
                    assert (receipt & 7) == 3 + priority[payee].index(payer)
                    assert receipt >> 3 == issue >> 3
                    arrival = stock[payee]
                assert -stock[payer] + arrival + step == 0
                residual += step
                payments += 1
                if payee == 40:
                    break
                payer = payee
            assert stock[source] == arrival + residual
            changes[source, str(residual)] += 1
        assert not any(tapes) and doors == list(start)
        assert sum(exits.values()) == len(launchers)
        assert sum(stock[i] for i in launchers) == sum(
            boundary[i] * n for i, n in exits.items()
        )
        programs[name] = {
            "grants": len(launchers),
            "payments": payments,
            "pairedWorkingPayments": payments - len(launchers),
            "collectorExits": dict(sorted(exits.items())),
            "grantResiduals": [
                {"source": s, "doorChange": d, "grants": n}
                for (s, d), n in sorted(changes.items())
            ],
        }
    assert [programs[name]["payments"] for name in PROGRAMS] == [
        5670,
        5670,
        11340,
        17010,
    ]
    return {
        "sourceValues": [str(v) for v in stock[:2]],
        "outletValues": {u: str(v) for u, v in boundary.items()},
        "programs": programs,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the observer records.")
    print(json.dumps(check(), indent=2))
