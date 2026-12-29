"""Audit antipodal catcher coincidences on a common source and detector enrollment."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REFERENCE = run_path(str(HERE.parents[1] / "chiral_count/flavour/port_sector/read.py"))


def panels():
    bank = REFERENCE["load"](REFERENCE["PAIRED"] / "books.json.gz")
    sites, chart = bank["sites"], bank["chart"]
    openings = list(product(range(3), repeat=6))
    state = {o: n for n, o in enumerate(openings)}
    rings = [[sites.index(v) for v in chart[str(u)][0]] for u in sites[:6]]
    canonical = [((i - 1) % 6, (i + 1) % 6, 6 + i) for i in range(6)]
    solo = run_path(str(REFERENCE["SOLO"] / "read.py"))
    recurrent = [
        state[tuple(rings[i].index(canonical[i][hand]) for i, hand in enumerate(tree))]
        for tree in solo["roots"]()
    ]
    assert len(set(recurrent)) == 320
    outs, later = {}, {}
    recover = REFERENCE["recover"]
    for n, frame in enumerate(bank["singles"]):
        for s, raw in enumerate(frame):
            (outs[n, s],) = recover(raw, (s,), sites, chart)
            next_doors = []
            for i, o in enumerate(openings[n]):
                issued = sum(w < 3 for w in bytes.fromhex(raw.get(str(i), "")))
                next_doors.append((o + issued) % 3)
            later[n, s] = state[tuple(next_doors)]

    pairs = list(combinations_with_replacement(range(6), 2))
    scores = {}
    direct = Counter()
    for n, frame in enumerate(bank["pairs"]):
        for a, b in combinations(range(6), 2):
            raw = frame[pairs.index((a, b))]
            landed = recover(raw, (a, b), sites, chart)
            if rings[a][openings[n][a]] == 6 + a and rings[b][openings[n][b]] == 6 + b:
                assert landed == (a, b)
                assert sum(len(bytes.fromhex(text)) for text in raw.values()) == 4
                direct[a, b] += 1
            if b == a + 3:
                # Predict the simultaneous two-catcher pair on independently observed singles,
                # propagating only the new doors left by the first paid launch.
                assert landed == tuple(sorted((outs[n, a], outs[later[n, a], b])))
                assert landed == tuple(sorted((outs[n, b], outs[later[n, b], a])))
                scores[n, a] = landed
    assert set(direct.values()) == {81} and len(direct) == 15
    return recurrent, outs, scores


def classify(enroll, outcomes):
    rows = []
    for i in range(3):
        cells = Counter(tuple(sorted(outcomes(n, i))) for n in enroll)
        same = cells[i, i + 3]
        cw = (i + 1) % 3
        ccw = (i + 2) % 3
        first, second = cells[cw, cw + 3], cells[ccw, ccw + 3]
        rows.append((same, first, second, len(enroll) - same - first - second))
    assert len(set(rows)) == 1
    return rows[0]


def bound(row, minimum):
    # A positive, stationary column efficiency and unknown row luminosity
    # cancel in the cyclic product. Enforce the positive angular lower ratio.
    front, left, right, others = row
    side = min(left, right)
    error = max(0, (minimum * front - side) / (1 + minimum))
    assert side + error >= minimum * (front - error)
    return error, F(side, front) / minimum


def main():
    recurrent, singles, joint = panels()
    for sample, expected, separate in (
        (recurrent, (68, 10, 10, 232), (64, 10, 10, 236)),
        (range(729), (189, 37, 13, 490), (185, 37, 13, 494)),
    ):
        active = classify(sample, lambda n, i: joint[n, i])
        restored = classify(sample, lambda n, i: (singles[n, i], singles[n, i + 3]))
        assert active == expected and restored == separate
        half = bound(active, F(1, 2))
        regular = bound(active, F(5, 8))
        if len(sample) == 320:
            assert half == (16, F(5, 17)) and regular == (20, F(4, 17))
        else:
            assert half == (F(163, 3), F(26, 189)) and regular == (
                F(841, 13),
                F(104, 945),
            )
        print(
            f"{len(sample)} openings per rotation: joint {active}, restored singles {restored}."
        )
        print(
            f"Angle-free and 60-degree minimum errors per trial: {half[0] / len(sample)}, {regular[0] / len(sample)}."
        )
    print(
        "All 1,215 direct two-contact terminal standards register the intended catcher pair. Door-updated singles predict all 2,187 opposed-source joint catches."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
