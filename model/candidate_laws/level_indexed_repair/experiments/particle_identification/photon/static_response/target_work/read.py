"""Infer the competing collectors' paid work solely from the six solo calibrations."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
STATIC = runpy.run_path(str(HERE.parent / "read.py"))


def solve(matrix, rhs):
    """Solve the small measured calibration system over the rationals."""
    n = len(rhs)
    tab = [list(row) + [v] for row, v in zip(matrix, rhs, strict=True)]
    for i in range(n):
        pivot = next(k for k in range(i, n) if tab[k][i])
        tab[i], tab[pivot] = tab[pivot], tab[i]
        tab[i] = [x / tab[i][i] for x in tab[i]]
        for j in range(n):
            if j != i:
                factor = tab[j][i]
                tab[j] = [a - factor * b for a, b in zip(tab[j], tab[i], strict=True)]
    return tuple(row[-1] for row in tab)


def audit():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    intact = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    sites, chart, initial = (intact[k] for k in ("sites", "chart", "initial"))
    incoming = [chart[str(u)][1] for u in sites]
    outgoing = [
        [sites.index(v) if v in sites else None for v in chart[str(u)][0]]
        for u in sites
    ]
    intact_paths, response, _ = STATIC["read_archive"]("books.json.gz")
    groups = [(i,) for i in range(6)] + list(combinations(range(6), 2)) + [(0, 1, 5)]

    def receipts(frame, src, targets, hand):
        active = sorted(({0, 1, 2, 3, 4, 5} - set(targets)) | {6})
        science, queries = frame
        if src is None:
            assert not science
            path = ()
        else:
            path = STATIC["path_from_books"](
                science, src, hand, active, sites, incoming, outgoing
            )
        savings = []
        for t, attempts in zip(targets, queries, strict=True):
            assert len(attempts) in (2, 3)
            assert all(a == {"books": {}, "status": 8} for a in attempts[:-1])
            u, side = sites[t], hand[t]
            v = chart[str(u)][0][side]
            slot = 3 + chart[str(v)][1].index(u)
            assert attempts[-1] == {
                "status": 0,
                "books": {str(u): f"{side:02x}", str(v): f"{slot:02x}"},
            }
            saving = 2 - (len(attempts) - 1)
            assert saving == int(bool(path) and path[-1] == t)
            savings.append(saving)
        return path, savings

    means, samples = {}, {}
    assert set(data["groups"]) == {"".join(map(str, targets)) for targets in groups}
    for targets in groups:
        cases = data["groups"]["".join(map(str, targets))]
        sources = list(range(6))
        if len(targets) == 1:
            sources.append(targets[0] + 6)
        assert set(cases) == {"dark"} | {str(s) for s in sources}
        assert receipts(cases["dark"], None, targets, initial.copy())[1] == [0] * len(
            targets
        )
        for src in sources:
            rows, hands = cases[str(src)], initial.copy()
            seen, total = set(), Counter()
            for row in rows:
                key = tuple(hands)
                assert key not in seen
                seen.add(key)
                _, savings = receipts(row, src, targets, hands)
                total.update(dict(zip(targets, savings, strict=True)))
            assert hands == initial
            means[targets, src] = tuple(F(total[t], len(rows)) for t in targets)
            samples[targets, src] = len(rows)

    h = [[means[(i,), s][0] for s in range(6)] for i in range(6)]
    # On a one-source intact cycle, multiplying the three-door balance by
    # this target's harmonic hitting fraction cancels every other station.
    # The three neighbours were all measured as grant sources independently.
    reconstructed = []
    leakage = []
    for t in range(6):
        reduction = sum(means[(t,), j][0] for j in outgoing[t])
        diagonal = 1 / (3 - reduction)
        reconstructed.append([diagonal * value for value in h[t]])
    # Recover the response operator from these work prices BEFORE checking
    # it against the independent outgoing-ticket experiment.
    identity = [[F(i == j) for j in range(6)] for i in range(6)]
    columns = [solve(reconstructed, col) for col in identity]
    for i in range(6):
        row = [col[i] for col in columns]
        for j in range(6):
            if i != j:
                assert row[j] == -int(j in outgoing[i])
        leakage.append(sum(row))
    assert leakage == [F(2, 3)] + [F(1)] * 5
    assert reconstructed == response["one"]
    assert all(
        reconstructed[i][j] == reconstructed[j][i] for i in range(6) for j in range(6)
    )
    comparisons = 0
    naive_misses = 0
    for targets in groups[6:]:
        matrix = [[h[t][u] for u in targets] for t in targets]
        for src in range(6):
            solo = tuple(h[t][src] for t in targets)
            predicted = solve(matrix, solo)
            assert sum(predicted) <= 1 and min(predicted) >= 0
            assert means[targets, src] == predicted
            naive_misses += solo != predicted
            comparisons += 1

    matched_count, passive_misses = 0, 0
    assert set(data["matched"]) == {f"{t}/{s}" for t in range(6) for s in range(6)}
    passive = [[F(0) for _ in range(6)] for _ in range(6)]
    for src in range(6):
        originals = intact_paths[f"one/{src}"]
        for t in range(6):
            seen = sum(t in path for path in originals)
            passive[t][src] = F(seen, len(originals))
            passive_misses += passive[t][src] != h[t][src]
            hands = initial.copy()
            rows = data["matched"][f"{t}/{src}"]
            assert set(rows) == {
                str(k) for k in (0, 1, 7, 19, 31) if k < len(originals)
            }
            for j, path in enumerate(originals):
                if str(j) in rows:
                    stopped, saved = receipts(rows[str(j)], src, (t,), hands.copy())
                    prefix = path[: path.index(t) + 1] if t in path else path
                    assert tuple(stopped) == tuple(prefix) and saved == [int(t in path)]
                    matched_count += 1
                for u in path[:-1]:
                    hands[u] = (hands[u] + 1) % 3
    assert (matched_count, comparisons, passive_misses) == (180, 96, 30)

    def cycle_ratios(readings):
        return {
            (i, j, k): (readings[i][j] * readings[j][k] * readings[k][i])
            / (readings[j][i] * readings[k][j] * readings[i][k])
            for i, j, k in combinations(range(6), 3)
        }

    assert set(cycle_ratios(h).values()) == {1}
    visits = cycle_ratios(passive)
    assert sum(value != 1 for value in visits.values()) == 17
    assert visits[0, 1, 3] == F(379, 360)
    assert passive[0][3] == F(5, 51)
    print(
        "Reciprocal triangle relations: 20/20 for saved work, 3/20 for passive visits."
    )
    assert naive_misses == 96
    assert means[(0, 3), 1] == (F(3, 8), F(1, 8))
    assert means[(0, 1, 5), 3] == (F(0), F(1, 7), F(1, 7))
    print("Native launches to recurrence:", sum(samples.values()))
    print(
        "Work recovers all 36 intact ticket responses. Exterior losses:",
        *(str(v) for v in leakage),
    )
    print(
        "All",
        comparisons,
        "held receiver panels predicted. Missed by independent solo prices:",
        naive_misses,
    )
    print(
        "Matched-opening prefixes:",
        matched_count,
        "of 180. Passive fractions differ in all 30 off-diagonal cases.",
    )
    for targets, src in (
        ((0,), 3),
        ((3,), 0),
        ((0, 3), 1),
        ((0, 1, 5), 3),
        ((0, 1, 5), 0),
    ):
        print(
            targets,
            "source",
            src,
            "work per launch",
            *(str(v) for v in means[targets, src]),
            "period",
            samples[targets, src],
        )
    return means, samples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
