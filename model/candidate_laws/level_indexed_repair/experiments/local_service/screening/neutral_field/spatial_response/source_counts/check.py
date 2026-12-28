"""Decode paired source differences from nominated recipient counts and first probe issues."""
import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
from profiles import COLD_SEEDS, DOSES, profiles  # noqa: E402


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def nominate(doors, intake, shift=0):
    """Nominate one physically recorded working receipt per payer."""
    panel = []
    for u, near in enumerate(doors):
        sides = [(shift + j) % 3 for j in range(3)]
        side = next(s for s in sides if near[s] < len(doors))
        receiver = near[side]
        assert near.count(receiver) == intake[receiver].count(u) == 1
        slot = 3 + intake[receiver].index(u)
        panel.append((side, receiver, slot))
    return panel


def reports(arm, panel):
    counts = []
    ends = []
    for u, (_, receiver, slot) in enumerate(panel):
        words = bytes.fromhex(arm["drive"][receiver])
        counts.append(sum(word % 8 == slot for word in words))
        # The first paid issue at u discloses the ready side at source clearance.
        ends.append(next(word % 8 for tape in arm["probes"]
                         for word in bytes.fromhex(tape[u]) if word % 8 < 3))
    return counts, ends


def decode(doors, selected, plus, minus):
    """Input consists only of the chart, the selected sides and two sets of reports."""
    plus_counts, plus_ends = plus
    minus_counts, minus_ends = minus
    change = [0] * len(doors)
    for u, near in enumerate(doors):
        start, end = minus_ends[u], plus_ends[u]
        extras = Counter((start + i) % 3 for i in range((end - start) % 3))
        cycles = plus_counts[u] - minus_counts[u] - extras[selected[u]]
        for side, v in enumerate(near):
            paid = cycles + extras[side]
            change[u] += paid
            if v < len(doors):
                change[v] -= paid
    return change


def balanced(doors, sides, plus, minus, omitted):
    """Use the independently specified zero total and discard this payer's count."""
    assert doors[omitted].count(len(doors)) == 1
    masked = []
    for counts, ends in (plus, minus):
        visible = [0 if u == omitted else n for u, n in enumerate(counts)]
        masked.append((visible, ends))
    provisional = decode(doors, sides, *masked)
    # One extra full turn at the omitted payer adds one signed collector deposit.
    masked[0][0][omitted] = -sum(provisional)
    return decode(doors, sides, *masked)


def unavoidable(doors):
    """For every pair of missed payers construct a nonzero balanced source difference."""
    n = len(doors)
    checked = 0
    for u, v in combinations(range(n), 2):
        turns = [0] * n
        if n not in doors[u]:
            turns[u] = 1
        elif n not in doors[v]:
            turns[v] = 1
        else:
            turns[u], turns[v] = 1, -1
        delta = [3 * k for k in turns]
        for payer, near in enumerate(doors):
            for payee in near:
                if payee < n:
                    delta[payee] -= turns[payer]
        assert any(delta) and sum(delta) == 0
        checked += 1
    return checked


def check():
    surveyed = book(PARENT.parents[1] / "books-1879.json.gz")["neighbours"]
    fs = profiles()
    cases = 0
    equal, unequal = 0, 0
    balanced_checks = 0
    for seed in COLD_SEEDS:
        for order in ("standard", "reversed"):
            bank = book(PARENT / f"books-{seed}-{order}.json.gz")
            doors = bank["doors"]
            assert doors == surveyed
            panel = nominate(doors, bank["intake"])
            sides = [row[0] for row in panel]
            for name, shots in bank["exposures"].items():
                assert set(map(int, shots)) == set(DOSES)
                for dose, arms in shots.items():
                    plus, minus = (reports(arm, panel) for arm in arms)
                    delta = decode(doors, sides, plus, minus)
                    assert delta == [int(dose) * x for x in fs[name]]
                    for u, row in enumerate(doors):
                        if len(doors) in row:
                            assert balanced(doors, sides, plus, minus, u) == delta
                            balanced_checks += 1
                    cases += 1
                    if plus[1] == minus[1]:
                        equal += 1
                    else:
                        unequal += 1
    assert cases == 196
    control = {}
    for order, bank in book(HERE / "held.json.gz").items():
        doors = bank["doors"]
        assert doors == surveyed
        panel = nominate(doors, bank["intake"])
        sides = [row[0] for row in panel]
        plus, minus = (reports(arm, panel) for arm in bank["arms"])
        assert plus[1] == minus[1]
        assert [a-b for a,b in zip(plus[0], minus[0], strict=True)] == [int(u==2) for u in range(38)]
        recovered = decode(doors, sides, plus, minus)
        expected = [3*int(u==2) - doors[2].count(u) for u in range(38)]
        assert recovered == expected
        # Validate bilateral words on the held aperture without using payer reports to decode.
        for arm in bank["arms"]:
            for u, near in enumerate(doors):
                paid = bytes.fromhex(arm["drive"][u])
                for side, v in enumerate(near):
                    if v == len(doors):
                        continue
                    slot = 3 + bank["intake"][v].index(u)
                    got = bytes.fromhex(arm["drive"][v])
                    assert [w >> 3 for w in paid if w%8==side] == [w >> 3 for w in got if w%8==slot]
        control[order] = dict(
            payee=panel[2][1], counts=[plus[0][2], minus[0][2]],
            firstProbeSideAt2=plus[1][2], recovered={u:x for u,x in enumerate(recovered) if x}
        )
    return dict(pairedComparisons=cases, equalClosingSides=equal, unequalClosingSides=unequal,
                balancedOmissionsChecked=balanced_checks, balancedMissedPairsChecked=unavoidable(surveyed),
                fixedDirectedCounts=len(surveyed), reportingPayees=len({v for _,v,_ in panel}),
                missingCounterControl=control)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print(result, end="")
