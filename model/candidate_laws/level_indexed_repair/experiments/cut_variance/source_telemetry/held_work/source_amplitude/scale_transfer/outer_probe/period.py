"""Prove a common first-exit period from the paid last doors on every source arm."""

from fractions import Fraction
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from disjoint_cuts import CUT, book, load  # noqa: E402
from cut_variance.shared.measure import rims  # noqa: E402
from cut_variance.source_telemetry.held_work.verify import after_source  # noqa: E402


def full_turns(neighbors, launcher):
    """Solve (3I - A)u=e_launcher by exact sparse symmetric elimination."""
    homes = set(neighbors)
    matrix = {
        h: {h: Fraction(3), **{v: Fraction(-1) for v in near if v in homes}}
        for h, near in neighbors.items()
    }
    rhs = {h: Fraction(int(h == launcher)) for h in homes}
    pivots = []
    while matrix:
        h = min(matrix, key=lambda i: (len(matrix[i]), i))
        row = matrix.pop(h)
        diagonal = row.pop(h)
        assert diagonal > 0
        pivots.append((h, diagonal, row, rhs[h]))
        for v, a in row.items():
            assert matrix[v].pop(h) == a
            for w, b in row.items():
                matrix[v][w] = matrix[v].get(w, 0) - a * b / diagonal
            rhs[v] -= a * rhs[h] / diagonal
    answer = {}
    for h, diagonal, row, value in reversed(pivots):
        answer[h] = (value - sum(a * answer[v] for v, a in row.items())) / diagonal
    dose = lcm(*(q.denominator for q in answer.values()))
    turns = {h: int(q * dose) for h, q in answer.items()}
    for h, near in neighbors.items():
        assert turns[h] > 0
        assert 3 * turns[h] - sum(turns.get(v, 0) for v in near) == dose * (
            h == launcher
        )
    assert reduce(gcd, turns.values(), dose) == 1
    return dose, turns


def last_exit_depth(neighbors, hand):
    longest = 0
    for h in neighbors:
        seen = set()
        while h in neighbors:
            if h in seen:
                return None
            seen.add(h)
            h = neighbors[h][(hand[h] - 1) % 3]
        longest = max(longest, len(seen))
    return longest


def analyze():
    cold_last = json.loads((HERE / "last_payments.json").read_text())
    records = load(HERE.parent / "books.json.gz")
    ret = {}
    for seed in (1499, 1500, 1501):
        source = load(
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): row for h, row in source["sites"].items()}
        region, rim = list(rims(sites, source["sink"]))[8]
        adjacency = {h: sites[h]["near"] for h in region}
        assert all(
            h in adjacency[v] for h in region for v in adjacency[h] if v in region
        )
        dose, turns = full_turns(adjacency, 0)
        depths = {}
        for pattern, tape in records[str(seed)].items():
            local = book(tape)
            st = after_source(sites, local)
            hand = {}
            for h in region:
                side, ordinal, sent_at, dest, received_at = cold_last[str(seed)][str(h)]
                assert sites[h]["sent"][side] == ordinal and adjacency[h][side] == dest
                assert (
                    sent_at == sites[h]["credit"] + sites[h]["debit"]
                    and received_at > 0
                )
                latest = next(
                    (b & 7 for b in reversed(local.get(h, b"")) if (b & 7) < 3), side
                )
                hand[h] = (latest + 1) % 3
                assert hand[h] == st[h]["hand"]
            depth = last_exit_depth(adjacency, hand)
            assert depth is not None
            depths[pattern] = depth
        assert len(depths) == 81
        # A cyclic comparison verifies that our last-exit test can reject
        # data. Rewire the previous-door choices at a single adjacent pair.
        x, y = 0, next(h for h in adjacency[0] if h in region)
        bad = {h: sites[h]["hand"] for h in region}
        bad[x] = (adjacency[x].index(y) + 1) % 3
        bad[y] = (adjacency[y].index(x) + 1) % 3
        assert last_exit_depth(adjacency, bad) is None
        # Delete the last issue at x and y from the proposed full-turn
        # script. In the cyclic control these removed edges face one another.
        # This shorter (possibly unordered) script is still balanced at
        # every home and is an upper bound on every legal clearance.
        reduced = {h: 3 * turns[h] - int(h in (x, y)) for h in region}
        for h in region:
            receipts = sum(turns[v] for v in adjacency[h] if v in region)
            for payer in (x, y):
                last = adjacency[payer][(bad[payer] - 1) % 3]
                receipts -= last == h
            assert dose * int(h == 0) + receipts == reduced[h]
        counts = {f"{h}->{v}": turns[h] for h, v in rim}
        assert sum(counts.values()) == dose
        ret[seed] = dict(
            period=dose,
            wholeTurns=dict(sorted(turns.items())),
            exitsPerPeriod=counts,
            lastExitDepths=depths,
            cyclicDoorControl=[x, y],
        )
    return ret


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    result = analyze()
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    path = HERE / "period.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    for h, row in result.items():
        print(
            f"{h}: period {row['period']}, forest depths {min(row['lastExitDepths'].values())}..{max(row['lastExitDepths'].values())}"
        )
