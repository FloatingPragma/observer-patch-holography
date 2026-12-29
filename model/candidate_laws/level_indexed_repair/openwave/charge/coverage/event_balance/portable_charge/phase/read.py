"""Test the period of a portable phase difference on paid Level 0 contacts."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = run_path(str(HERE.parent / "ternary/read.py"))

# Each entry weights one of the forty measured three-door turns.
FULL = (13,-14,-6,5,-6,5,1,-2,1,-2,-6,5,1,-2,1,-2,1,-2,1,-2,
        -1,0,-1,0,-1,0,-1,0,-1,0,-1,0,0,-1,0,-1,0,-1,-1,0)
PAIRED = (3,-4,-2,1,-2,1,0,-1,0,-1,-2,1,0,-1,0,-1,0,-1,0,-1,
          -1,0,-1,0,-1,0,-1,0,-1,0,-1,0,1,-2,1,-2,1,-2,-4,3)

# Two witness instruments in 24ths and sixths of a turn respectively.
IN_24 = (0,23,22,1,0,23,5,18,22,1,23,0,22,1,0,23,23,0,0,23,
         10,13,5,18,22,1,0,23,0,23,23,0,5,18,22,1,0,23,22,1)
IN_6 = (1,0,0,0,5,3,1,0,0,0,1,0,4,0,4,0,2,3,1,3,
        0,3,2,0,0,3,3,0,1,0,0,0,0,0,2,3,4,3,0,0)


def working_contacts():
    """Use the local paid issues to put bilateral working contacts in door order."""
    survey = PROBE["load_books"](HERE.parent / "receipts.json.gz")
    turns = {}
    for mount in survey.values():
        for worker, raw in mount["turns"].items():
            u = int(worker)
            targets = mount["roster"][worker][0]
            books = PROBE["unpack"](raw)
            assert u not in turns and sorted(w % 8 for w in books[u]) == [0, 1, 2]
            assert set(books) == {u, *targets}
            for word in books[u]:
                k = word % 8
                v = targets[k]
                slot = mount["roster"][str(v)][1].index(u) + 3
                assert books[v] == bytes([word - k + slot])
            turns[u] = targets
    assert set(turns) == set(range(40))
    assert all(u in turns[v] for u, vs in turns.items() for v in vs)
    return turns


def balance(weights, turns):
    return {u: 3 * weights[u] - sum(weights[v] for v in vs)
            for u, vs in turns.items()}


def read_phase(cut, weights, period, turns):
    """Score fresh door probes plus recorded exits, without the funded source label."""
    total = 0
    for u, (mounted, _) in cut["roster"].items():
        peers = turns[u]
        for actual, expected in zip(mounted, peers, strict=True):
            assert actual == (40 if expected // 2 == cut["collector"] else expected)
        increments = [weights[u] - weights[v] for v in peers]
        assert sum(increments) % period == 0
        total += sum(increments[:cut["after"][u]]) - sum(increments[:cut["before"][u]])
        if 40 in mounted:
            total += cut["exits"][u] * weights[peers[mounted.index(40)]]
    return Fraction(total % period, period)


def audit():
    turns = working_contacts()
    for coeff, expected in [(FULL, {0: 24, 1: -24}),
                            (PAIRED, {0: 6, 1: -6, 38: -6, 39: 6})]:
        assert {u: n for u, n in balance(coeff, turns).items() if n} == expected
    assert sum(map(abs, FULL)) == 88
    assert all(IN_6[u] == 0 for u in (30, 31, 32, 33, 38, 39))
    assert PROBE["MOUNTS"] == (19, 16, 15)
    checks = Counter()
    results = {}
    for cut in PROBE["cuts"]():
        for weights, period in [(IN_24, 24), (IN_6, 6)]:
            assert all(v % period == 0 for v in balance(weights, turns).values())
            value = read_phase(cut, weights, period, turns)
            expected = sum(weights[u] for u in cut["sources"]) % period
            assert value == Fraction(expected, period)
            checks[period] += 1
            results[period, cut["collector"], cut["program"]] = value
    assert checks == {24: 39, 6: 39}
    for period, copies in [(24, 8), (6, 2)]:
        for m in PROBE["MOUNTS"]:
            diff = (results[period, m, "0"] - results[period, m, "1"]) % 1
            assert diff == Fraction(1, period)
            assert results[period, m, "blank"] == 0
        possible = {Fraction(copies * j, period) % 1 for j in range(period)}
        assert possible == {0, Fraction(1, 3), Fraction(2, 3)}
        assert all(any((n * j) % period == period // 2 for j in range(period))
                   for n in range(1, copies))
    return results


def replay_frame():
    runs = audit()
    measured = (runs[24, 19, "0"] - runs[24, 19, "1"]) % 1
    grounded = (runs[6, 19, "0"] - runs[6, 19, "1"]) % 1
    return {
        "label": "Compare one phase exposure with equal repeats",
        "evidence": "event_balance/portable_charge/phase/README.md",
        "substrate": "Use the forty paid three-door turns and post-clearance probes on three whole Level 0 placements.",
        "observer": "Each worker reveals its next door on a matched copy. Each outlet counts its own exits.",
        "clock": "Each source brackets its grants on its receipt clock. Workers date the first funded probe after clearance.",
        "reading": "One setting can give a half-turn on a portable phase meter. Eight equal subexposures exclude that answer if their phases add. Two suffice if the two stock phases at home 19 agree. A physical electric coupling and exposure calibration are open.",
        "values": [
            {"label": "Book-derived contrast with independent outlet gains", "value": f"{measured} turn"},
            {"label": "Book-derived contrast with zero outlet gains", "value": f"{grounded} turn"},
            {"label": "Allowed full contrasts after subdivision", "value": "0, ⅓ or ⅔ turn"},
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    values = audit()
    for period in (24, 6):
        print(f"Meter in 1/{period} turns, source 0 and source 1:",
              values[period, 19, "0"], values[period, 19, "1"])
    print("All 39 native comparisons passed on both meters.")
