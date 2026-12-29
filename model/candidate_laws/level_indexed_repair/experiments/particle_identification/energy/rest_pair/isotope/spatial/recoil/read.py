"""Recover the funding permutation and test a held mass-centroid contrast."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
PRIOR = PI / "energy/recoil"
IDENTITY, FORWARD, BACKWARD = (0, 1, 2), (1, 2, 0), (2, 0, 1)
SWAPS = ((1, 0, 2), (0, 2, 1), (2, 1, 0))


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_price(rows, chart, trapped, traps):
    for u in traps:
        cost, issue, credit, word, v, heard, receipt, refusals = rows[str(u)]
        assert chart[str(u)][0][word] == v and chart[str(v)][1][receipt - 3] == u
        assert int(u in trapped) == credit
        assert cost == 2 - credit and (issue, heard) == (1, 1)
        assert refusals == [[k, 0, credit] for k in range(cost)]


def observations():
    raw = archive(HERE / "books.json.gz")
    earlier = archive(PRIOR / "books.json.gz")
    near = {int(k): v for k, v in earlier["physicalNeighbours"].items()}
    intake = {int(k): v for k, v in earlier["priority"].items()}
    follow = run_path(str(PRIOR / "read.py"))["follow"]
    donors, traps, ring = raw["donors"], raw["traps"], raw["ring"]
    assert donors == [2027, 1835, 1875] and traps == [2002, 1898, 1962]
    assert earlier["atlas"]["A"]["ring"] == ring
    site = earlier["atlas"]["A"]["ports"]
    assert all(
        site[str(2 * i)]["donors"][0] == d and site[str(2 * i)]["trap"] == t
        for i, (d, t) in enumerate(zip(donors, traps, strict=True))
    )
    check_price(raw["before"], raw["priceChart"], set(), traps)
    totals, permutations_seen = [], set()
    calibrated = {}
    trap_books = []
    for u in traps:
        assert raw["priceChart"][str(u)] == [near[u], intake[u]]
    for name, row in raw["trials"].items():
        paid, dates = Counter(), Counter()
        destination = {}
        for phase in row["phases"]:
            states, ambiguous, count, events = follow(phase, near, intake)
            assert not ambiguous and len(states) == 1
            for u, (debit, credit) in phase["opening"].items():
                assert (
                    dates[int(u), "pay"] == debit and dates[int(u), "receive"] == credit
                )
            for (u, _), (kind, key, v, _) in events.items():
                dates[u, kind] += 1
                if kind == "pay":
                    paid[u, v] += 1
            positions, paths = states[0]
            for d, u, path in zip(phase["donors"], positions, paths, strict=True):
                i, j = donors.index(d), traps.index(u)
                assert i not in destination and path[0] == d and path[-1] == u
                destination[i] = j
        stopped = {traps[j] for j in destination.values()}
        check_price(row["prices"], raw["priceChart"], stopped, traps)
        if name.startswith("omit"):
            assert stopped == set(traps) - {traps[int(name.split("-")[1])]}
            continue
        perm = tuple(destination[i] for i in range(3))
        permutations_seen.add(perm)
        trap_books.append(
            tuple(
                "".join(phase["pages"].get(str(u), "") for phase in row["phases"])
                for u in traps
            )
        )
        totals.append(paid)
        assert (
            sum(paid.values()) == 21 and row["prices"] == raw["trials"]["all"]["prices"]
        )
        if name == "all":
            assert (
                perm == FORWARD
                and row["phases"][0]["pages"]
                == earlier["arms"]["same/0,2,4/000"]["pages"]
            )
        elif name.endswith("first"):
            i, j = map(int, name.split("-")[1])
            assert perm[i] == j and perm[j] == i
        else:
            assert perm == IDENTITY
        calibrated[perm] = tuple(row["prices"][str(u)][0] for u in traps)
    assert trap_books == [trap_books[0]] * len(trap_books) and all(
        len(word) == 2 for word in trap_books[0]
    )
    assert len(totals) == 13 and len(raw["trials"]) == 16
    assert totals == [totals[0]] * len(totals)
    internal = {(u, v): n for (u, v), n in totals[0].items() if u in ring and v in ring}
    assert internal == {(u, ring[(k + 1) % 6]): 1 for k, u in enumerate(ring)}
    assert permutations_seen == set(permutations(IDENTITY)) - {BACKWARD}
    for perm in permutations_seen | {BACKWARD}:
        necessary = sum((2 * j - 2 * i) % 6 for i, j in enumerate(perm))
        assert (necessary <= 6) == (perm != BACKWARD)
    assert len(set(calibrated.values())) == 1
    return calibrated


def infer(values):
    base = values[IDENTITY]
    d01, d12, held = [values[s] - base for s in SWAPS]
    turn = values[FORWARD] - base
    if d01 == 0:
        return None
    r = (turn - d01 - d12) / d01
    if r == 0:
        return None
    forecast = (1 + r) * (d01 + d12 / r)
    return r, forecast, held


def main():
    prices = observations()
    assert all(
        infer({p: row[j] for p, row in prices.items()}) is None for j in range(3)
    )
    for mass, x, gain, zero in (
        ((F(1), F(3), F(6)), (5, -4, 7), F(1, 2), 12),
        ((F(1), F(3), F(6)), (0, 9, 4), F(-3), -17),
    ):
        assert sum(mass) == 10
        values = {
            perm: zero
            + gain * sum(mass[i] * x[j] for i, j in enumerate(perm)) / sum(mass)
            for perm in prices
        }
        ratio, predicted, measured = infer(values)
        assert ratio == F(3, 2) and predicted == measured
        # This held discrepancy is not used to select any of the other four settings.
        values[SWAPS[2]] += F(1, 17)
        ratio_after, predicted_after, measured_after = infer(values)
        assert (ratio_after, predicted_after) == (
            ratio,
            predicted,
        ) and measured_after != predicted
    print(
        "All five possible funding permutations measured. Every complete exposure uses six ring payments."
    )
    print(
        "Each catcher purchases its next task for one grant for all three origins; every withheld origin opens a two-grant control."
    )
    print(
        "The held centroid test recovers gap ratio 3/2 on two synthetic projections and rejects the altered fifth reading."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for certification.")
    main()
