"""Decode compensated turns and the charge contrast on the measured five-contact path."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
EVENT = HERE.parents[1]
PARENT = runpy.run_path(str(EVENT / "read.py"))
MATRIX = runpy.run_path(str(HERE.parent / "check.py"))
WORKERS = (0, 16, 10)
OUTLETS = range(32, 38)
CHAIN = ((0, 5, 1), (16, 5, -1), (16, 19, 1), (10, 19, -1), (10, 1, 1))


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def tickets(words, u, near, priority):
    tapes = {int(h): bytes.fromhex(s) for h, s in words.items()}
    out = []
    expected = defaultdict(list)
    for issue in tapes.pop(u, b""):
        k = issue & 7
        assert k < 3
        v = near[u][k]
        out.append(v)
        if v < len(near):
            expected[v].append((issue & ~7) | (3 + priority[v].index(u)))
    assert {v: bytes(tape) for v, tape in expected.items()} == tapes
    return out


def prices(row, u, near, priority):
    result = {}
    assert len(row) == 4 and row[0] == [8, {}]
    for cost, (status, words) in enumerate(row[1:], 1):
        assert status == 0
        (v,) = tickets(words, u, near, priority)
        result[v] = cost
    assert set(result) == set(near[u])
    return result


def gauge_steps(near):
    solve = MATRIX["solution"]
    n = len(near)
    grounded = [
        [3 * (i == j) - ns.count(j) for j in range(n)] for i, ns in enumerate(near)
    ]
    stock = list(
        zip(*(solve(grounded, [int(i == j) for i in range(n)]) for j in OUTLETS))
    )
    delta = {}
    for u, ns in enumerate(near):
        for v in ns:
            peer = stock[v] if v < n else tuple(int(u == j) for j in OUTLETS)
            delta[u, v] = tuple(x - y for x, y in zip(stock[u], peer, strict=True))
        assert not any(map(sum, zip(*(delta[u, v] for v in ns), strict=True)))
    contrast = tuple(x - y for x, y in zip(stock[0], stock[1], strict=True))
    assert contrast == tuple(F((-1) ** j, 81) for j in range(6))
    summed = tuple(sum(sign * delta[u, v][j] for u, v, sign in CHAIN) for j in range(6))
    assert contrast == summed

    def flat_rows(sites):
        return [delta[u, v] for u in sites for v in near[u][:2]]

    # Any failure of row span leaves a gain direction satisfying all the tested
    # zero contrasts yet carrying a nonzero source difference.
    for pair in combinations(range(n), 2):
        assert solve(list(zip(*flat_rows(pair))), contrast) is None
    assert solve(list(zip(*flat_rows(WORKERS))), contrast) is not None
    gains = tuple(F(15, 2) if j % 2 == 0 else F(-6) for j in OUTLETS)
    dot = MATRIX["dot"]
    assert (dot(stock[0], gains), dot(stock[1], gains)) == (1, F(1, 2))
    example = {u: [dot(delta[u, v], gains) for v in near[u]] for u in WORKERS}
    assert example == {0: [0, 0, 0], 16: [F(1, 2), F(-1, 2), 0], 10: [0, 0, 0]}

    # This expression is one two-setting contrast at 0 and two weighted
    # contrasts at 16 and 10. The reference of each local reading is arbitrary.
    for j in range(6):
        b = {u: (0, delta[u, near[u][0]][j], -delta[u, near[u][2]][j]) for u in WORKERS}
        assert (
            b[0][0]
            - b[0][2]
            + b[16][1]
            + b[16][2]
            - 2 * b[16][0]
            + b[10][0]
            + b[10][1]
            - 2 * b[10][2]
        ) == contrast[j]
    return example


def measure():
    data = load(HERE / "books.json.gz")
    old = load(EVENT / "receipts.json.gz")
    initial, near, priority = PARENT["SURVEY"]["survey"]()
    cal = PARENT["SURVEY"]["MODEL"]["read"]("calibration.json.gz")
    cold = next(
        row for row in cal["openings"] if (row["seed"], row["reverse"]) == (5007, False)
    )
    assert [near[u] for u in WORKERS] == [[3, 11, 5], [19, 27, 5], [15, 19, 1]]
    assert (
        data["preparation"]
        == old["shared/0"]["preparation"]
        == old["shared/1"]["preparation"]
    )
    assert set(data["arms"]) == {"blank", "0", "1"}
    after_prep = list(initial)
    PARENT["read_run"](data["preparation"], [1] * 14, after_prep, near, priority)
    payees = {}
    total = 0
    for source, arm in data["arms"].items():
        hand = after_prep.copy()
        release = [] if source == "blank" else [int(source)]
        if release:
            assert arm["release"] == old[f"shared/{source}"]["pulses"][0]["words"]
        exits = PARENT["read_run"](arm["release"], release, hand, near, priority)
        assert exits == ([35] if release else [])
        prefix = {
            u: bytes.fromhex(
                cold["books"][u]
                + data["preparation"].get(str(u), "")
                + arm["release"].get(str(u), "")
            )
            for u in range(38)
        }
        for u in WORKERS:
            first = prices(arm["prices"][str(u)], u, near, priority)
            initial_door = near[u][hand[u]]
            assert first[initial_door] == 1
            targets = sorted(near[u], key=first.get)
            assert [first[v] for v in targets] == [1, 2, 3]
            series = arm["experiments"][str(u)]
            payees[source, u] = []
            for k, run in enumerate(series):
                total += 1
                assert run["funding"] == [u] * k + targets[k:]
                assert run["witnesses"] == [u, *targets]
                payments = tickets(run["operation"], u, near, priority)
                assert payments == targets[:k]
                stock = Counter({h: 1 for h in range(38)})
                stock.update(run["funding"])
                for v in payments:
                    stock[u] -= 1
                    stock[v] += 1
                assert [stock[h] for h in range(38)] == [
                    1 + int(h in targets) for h in range(38)
                ]
                dates = [sum((x & 7) >= 3 for x in prefix[v]) for v in [u, *targets]]
                debits = [
                    len(prefix[v]) - n
                    for v, n in zip([u, *targets], dates, strict=True)
                ]
                start, end = run["dates"]
                assert start == [[a, b] for a, b in zip(dates, debits, strict=True)]
                assert end == [[dates[0], debits[0] + k]] + [
                    [dates[i + 1] + int(i < k), debits[i + 1]] for i in range(3)
                ]
                for h, assay in enumerate(run["availability"]):
                    assert len(assay) == 1 + int(h in targets) and assay[-1] == [8, {}]
                    for status, events in assay[:-1]:
                        assert (
                            status == 0 and len(tickets(events, h, near, priority)) == 1
                        )
                costs = prices(run["workerPrices"], u, near, priority)
                (measured,) = tickets(run["probe"], u, near, priority)
                assert costs[measured] == 1 and measured == targets[k % 3]
                payees[source, u].append(measured)
            assert len(series) == 4
            assert (
                series[0]["workerPrices"]
                == series[3]["workerPrices"]
                == arm["prices"][str(u)]
            )
            assert series[0]["probe"] == series[3]["probe"]
    assert total == 36
    return total, payees, gauge_steps(near)


def replay_frame():
    n, payees, steps = measure()
    return {
        "label": "Turn one worker’s door at matched holdings",
        "substrate": "At workers 0, 16 and 10, compare zero, one, two or three paid turns. At each setting give any missed neighbour its deposit directly.",
        "observer": "The worker prices its three doors on copies. A separate funded issue identifies its actual next payee. All three neighbours can spend one extra unit on every setting.",
        "clock": "At 16 on the source-0 history, all operations start at receipt credit 108. Its issues and its neighbours’ receipt credits mark the paid turns.",
        "reading": "A full turn restores the immediate price and next payee. Equal stock and costs leave open whether charge changes with the door. Three calibrated local comparisons would determine the difference between the two sources.",
        "values": [
            {"label": "Measured settings across sources and workers", "value": str(n)},
            {
                "label": "Next payees at 16 after 0, 1, 2 and 3 paid issues",
                "value": ", ".join(map(str, payees["0", 16])),
            },
            {
                "label": "Conditional charge steps at 16 for the half-unit assignment",
                "value": ", ".join(map(str, steps[16])),
            },
        ],
        "evidence": "event_balance/local_calibration/turns/README.md",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify receipts.")
    n, payees, example = measure()
    print(
        n,
        "matched-holding preparations. Next payees at worker 16:",
        payees["0", 16],
        payees["1", 16],
    )
    print("Conditional signed charge steps in physical door order:", example)
