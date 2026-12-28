"""Infer a terminal response distance, then test it against independent path records."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_beams import AMP, CUT, GATES, after_source, book, load, one_column  # noqa: E402

# Each terminal enrolls its ONE inward port for counting incoming/outgoing
# tickets. No interior paths or neighbours enter the distance inversion.
INWARD = {6: 1, 9: 2, 11: 2, 13: 4, 28: 15, 47: 30, 51: 30}


def observed_counts(sites, arm):
    counts = []
    for caller in GATES:
        words = book(arm[f"open/{caller}"])
        issue_side = sites[caller]["near"].index(INWARD[caller])
        launches = sum(w & 7 == issue_side for w in words[caller])
        row = []
        for catcher in GATES:
            receive_side = 3 + sites[catcher]["priority"].index(INWARD[catcher])
            row.append(sum(w & 7 == receive_side for w in words.get(catcher, b"")))
        assert sum(row) == launches == 144
        counts.append(row)
    return counts


def inverse(matrix):
    """Exact Gauss-Jordan elimination on the grounded response matrix."""
    n = len(matrix)
    rows = [list(row) + [Q(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        k = next(k for k in range(j, n) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        pivot = rows[j][j]
        rows[j] = [x / pivot for x in rows[j]]
        for k in range(n):
            if k != j:
                factor = rows[k][j]
                rows[k] = [
                    x - factor * y for x, y in zip(rows[k], rows[j], strict=True)
                ]
    return [row[n:] for row in rows]


def terminal_distance(counts):
    n = len(counts)
    assert all(counts[i][j] == counts[j][i] for i, j in product(range(n), repeat=2))
    response = [
        [Q(i == j) - Q(x, sum(row)) for j, x in enumerate(row)]
        for i, row in enumerate(counts)
    ]
    kernel = inverse([r[:-1] for r in response[:-1]])
    for row in kernel:
        row.append(Q(0))
    kernel.append([Q(0)] * n)
    dist = []
    for i in range(n):
        row = []
        for j in range(n):
            voltage = [r[i] - r[j] for r in kernel]
            assert all(
                sum(a * u for a, u in zip(v, voltage, strict=True))
                == int(k == i) - int(k == j)
                for k, v in enumerate(response)
            )
            value = voltage[i] - voltage[j]
            assert value.denominator == 1
            row.append(int(value))
        dist.append(row)
    return dist


def spine(dist):
    n = len(dist)
    limbs = [
        min(
            Q(dist[i][j] + dist[i][k] - dist[j][k], 2)
            for j, k in combinations(set(range(n)) - {i}, 2)
        )
        for i in range(n)
    ]
    assert all(length == 1 for length in limbs)
    trunk = [
        [dist[i][j] - limbs[i] - limbs[j] if i != j else 0 for j in range(n)]
        for i in range(n)
    ]
    far, a, b = max((trunk[i][j], i, j) for i, j in combinations(range(n), 2))
    position = trunk[a]
    assert position[b] == far and all(
        trunk[i][j] == abs(position[i] - position[j])
        for i, j in combinations(range(n), 2)
    )
    return [
        [GATES[i] for i in range(n) if position[i] == x] for x in sorted(set(position))
    ]


def gram_pivots(dist, power, indices):
    """Positive exact Gram pivots certify affine dimension without a tolerance."""
    anchor, *points = indices
    gram = [
        [
            Q(
                dist[i][anchor] ** power
                + dist[j][anchor] ** power
                - dist[i][j] ** power,
                2,
            )
            for j in points
        ]
        for i in points
    ]
    pivots = []
    while gram:
        p = gram[0][0]
        assert p > 0
        pivots.append(str(p))
        gram = [
            [gram[i][j] - gram[i][0] * gram[0][j] / p for j in range(1, len(gram))]
            for i in range(1, len(gram))
        ]
    return pivots


def loop_erase(path):
    reduced = []
    for home in path:
        if home in reduced:
            del reduced[reduced.index(home) + 1 :]
        else:
            reduced.append(home)
    return reduced


def check():
    arch = load(HERE.parent / "books.json.gz")
    path_counts = Counter()
    joint_sources = {}
    misses = []
    examples = {}
    learned = None
    dist = None
    for seed in (1501, 1502):
        prefix = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(h): v for h, v in prefix["sites"].items()}
        joint = Counter()
        for placement in range(16):
            arm = arch[f"{seed}/{placement}"]
            measured = observed_counts(cold, arm)
            if learned is None:
                learned = measured
                dist = terminal_distance(learned)
            assert measured == learned
            sites = after_source(
                cold, book(prefix["modes"]["location"]["runs"][str(placement)]["words"])
            )
            # Read the grants from the original donors on this same native
            # source prefix. Four is their initial stock, one the final reserve.
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)]
            assert all(bit in (0, 1) for bit in bits)
            x, y = sum(bits[2:]), sum(bits[:2])
            sign = (-1) ** (x + y)
            assert sign == (-1) ** placement.bit_count()
            joint[x, y] += Q(2 + sign, 32)  # registered population at t=1/2
            for i, caller in enumerate(GATES):
                paths, tickets = one_column(sites, arm[f"open/{caller}"], caller, False)
                best = {}
                for path, ticket in zip(paths, tickets, strict=True):
                    catcher = path[-1]
                    if catcher == caller:
                        continue
                    predicted = dist[i][GATES.index(catcher)]
                    reduced = loop_erase(path)
                    assert len(reduced) - 1 == predicted
                    steps = len(path) - 1
                    path_counts[str(seed)] += 1
                    best[catcher] = min(best.get(catcher, steps), steps)
                    if seed == 1502 and placement == 0 and (caller, catcher) == (47, 9):
                        examples["47to9"] = dict(
                            path=path, firstAndLastTickets=ticket, length=predicted
                        )
                for j, catcher in enumerate(GATES):
                    if catcher != caller and best[catcher] != dist[i][j]:
                        misses.append(
                            [
                                seed,
                                placement,
                                caller,
                                catcher,
                                best[catcher],
                                dist[i][j],
                            ]
                        )
        marginals = (Q(1, 4), Q(1, 2), Q(1, 4))
        for (x, y), value in joint.items():
            assert value / (marginals[x] * marginals[y]) == Q(2 + (-1) ** (x + y), 2)
        joint_sources[str(seed)] = [
            [str(joint[x, y]) for y in range(3)] for x in range(3)
        ]
    five = [GATES.index(h) for h in (9, 11, 47, 51, 13)]
    return dict(
        gates=GATES,
        openCounts=learned,
        simultaneousSourceCountTableAtHalf=joint_sources,
        responseDistance=dist,
        spineGroups=spine(dist),
        positiveGramPivots={
            label: dict(
                seven=gram_pivots(dist, power, range(len(GATES))),
                five=gram_pivots(dist, power, five),
            )
            for label, power in (("rangeR", 2), ("rangeSqrtR", 1))
        },
        interTerminalFlights=path_counts,
        directedShortestMisses=misses,
        directedWindows=32 * len(GATES) * (len(GATES) - 1),
        examples=examples,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required")
    encoded = json.dumps(check(), indent=2) + "\n"
    file = HERE / "readings.json"
    if args.record:
        file.write_text(encoded)
    assert file.read_text() == encoded
    print(
        "Endpoint inversion, tree distances, Euclidean tests and held bilateral routes verified."
    )
