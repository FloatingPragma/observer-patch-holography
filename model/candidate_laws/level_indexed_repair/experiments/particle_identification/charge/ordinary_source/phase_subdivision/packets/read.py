"""Check two equal-budget packets on the complete Level 5 chart and their paid challenges."""

import argparse
import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from struct import iter_unpack

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def counts_at_cut(debits, ready, contacts, stock_input):
    incoming = {u: 0 for u in contacts}
    collected = 0
    after = {}
    for u, peers in contacts.items():
        full, extra = divmod(debits[u], 3)
        first = ready[u]
        after[u] = (first + extra) % 3
        for k, v in enumerate(peers):
            transfers = full + ((k - first) % 3 < extra)
            if v in contacts:
                incoming[v] += transfers
            else:
                collected += transfers
    assert collected == sum(stock_input.values())
    assert all(debits[u] - incoming[u] == stock_input.get(u, 0) for u in contacts)
    return after


def closing_phase(debits, ready, contacts, weight):
    total = 0
    for u, ns in contacts.items():
        # Whole cycles cost zero. Only the change of ready doors survives in this sum.
        for step in range(debits[u] % 3):
            v = ns[(ready[u] + step) % 3]
            total += weight[u] - weight.get(v, 0)
    return total % 9


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parents[1])
    source = parser.parse_args().source.resolve()
    sub = run_path(str(source / "phase_subdivision/read.py"))
    q, near = sub["chart"]()
    aq = sub["neighbours"](near, q)
    packets = {h: x + aq[h] // 3 for h, x in q.items()}
    assert (
        sum(packets.values()),
        sum(x > 0 for x in packets.values()),
        max(packets.values()),
    ) == (40447, 19571, 4)
    far = run_path(str(source / "far_flight.py"))
    layout = far["LAB"]["levels"]()
    start = load(far["ORDINARY"] / "flights.json.gz")
    ready = far["LAB"]["unpack"](start, "start", "<i")
    digits = gzip.decompress((source / "phase_subdivision/ninths.gz").read_bytes())
    t = dict(zip(sorted(q), digits, strict=True))
    base = {u: (-1 if u % 2 else 1) * t[u // 2] for u in layout}
    arms = load(HERE / "books.json.gz")
    prior = load(source / "books.json.gz")["arms"]["original"]["books"]["2330"]
    assert prior[1:3] == [680, 677]
    clock_meter = {}
    indices = (("1E", 1, 0), ("1O", 1, 1), ("3E", 3, 0), ("3O", 3, 1))
    exp = {
        "1E": (27618827, 81, 0, 6),
        "1O": (27623659, 1, 1, 3),
        "3E": (82849378, 163, 2, 0),
        "3O": (82849378, 163, 2, 0),
    }
    assert arms.keys() == exp.keys()
    debits, closing, words = {}, {}, {}
    for label, dose, lane in indices:
        arm = arms[label]
        received = arm["probe"]
        loads = {2 * h + lane: dose * g for h, g in packets.items()}
        encoded = bytes.fromhex(arm["debits_u16_le"])
        debits[label] = [n for (n,) in iter_unpack("<H", encoded)]
        counts = debits[label]
        assert len(counts) == 40960 and not any(
            n for u, n in enumerate(counts) if u not in layout
        )
        closing[label] = counts_at_cut(counts, ready, layout, loads)
        # Check reading on the original two independent ternary sectors before
        # applying any further phase calibration to the four anonymous closure cuts.
        for component in (0, 1):
            axis = {u: 3 * q[u // 2] for u in layout if u % 2 == component}
            assert (
                closing_phase(
                    counts, ready, layout, {u: axis.get(u, 0) for u in layout}
                )
                == 0
            )
        fine = closing_phase(counts, ready, layout, base)
        path, dates = sub["LOCAL"]["flight"](received, q)[:2]
        assert path[0] == 2330
        for u, (hand, _, _, raw) in received["books"].items():
            assert hand == closing[label][int(u)] and raw
        paid, credited = received["books"]["2330"][1:3]
        local_admissions = (paid - prior[1]) - (credited - prior[2])
        assert local_admissions == loads.get(2330, 0)
        clock_meter[label] = Fraction(sum(loads.values()), 3 * 40447) + Fraction(
            local_admissions, 6
        )
        assert 9 * clock_meter[label] % 9 == fine
        first = bytes.fromhex(received["books"]["2330"][3])[0] % 8
        assert (sum(counts), len(dates), first, fine) == exp[label]
        words[label] = {u: record[3] for u, record in received["books"].items()}
        print(
            label,
            "grants",
            sum(loads.values()),
            "issues",
            sum(counts),
            "fine ninths",
            fine,
            "probe: first side, jobs, local indices",
            first,
            len(dates),
            received["books"]["2330"][1:3],
        )
    assert sum(closing["1E"][u] != closing["1O"][u] for u in layout) == 26962
    assert (
        closing["3E"] == closing["3O"]
        and words["3E"] == words["3O"]
        and len(words["3E"]) == 66
    )
    assert clock_meter == {"1E": Fraction(2, 3), "1O": Fraction(1, 3), "3E": 2, "3O": 1}
    assert (clock_meter["3E"] - clock_meter["3O"]) / 3 == Fraction(1, 3)
    difference = {u: debits["3E"][u] - debits["3O"][u] for u in layout}
    assert all(
        n == 3 * q[u // 2] * (1 if u % 2 == 0 else -1) for u, n in difference.items()
    )
    assert sum(n % 9 != 0 for n in difference.values()) == 27034
    print(
        "Tripled packets: all 40,800 doors match; exactly 27,034 issue totals differ modulo nine."
    )


if __name__ == "__main__":
    assert __debug__
    main()
