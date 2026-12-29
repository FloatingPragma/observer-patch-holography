"""Read measured full turns, then predict an unused source pair across three collectors."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ALG = run_path(str(HERE.parent / "local_calibration/check.py"))
solve, dot = ALG["solution"], ALG["dot"]
MOUNTS = (19, 16, 15)
# A term compares the original collector 19 with the named alternate.
RECIPE = [(6, 15, 4), (7, 16, -2), (7, 15, 1), (9, 16, 2), (12, 15, -1)]
DIRECTIONS = bytes(x % 8 for x in range(256))
LABELS = bytes(x // 8 for x in range(256))
EXCEPT = [bytes(x for x in range(256) if x % 8 != i) for i in range(6)]


def read_books(tapes, roster, initial, holdings, grants):
    """Check each side in cyclic order and match the ordered payloads at both ends."""
    hands, amounts, exits, sent = dict(initial), dict(holdings), {}, {}
    total = 0
    for u, (near, _) in roster.items():
        word = tapes.get(u, b"")
        directions = word.translate(DIRECTIONS)
        assert all(k < 6 for k in set(directions))
        out = directions.translate(None, b"\x03\x04\x05")
        if out:
            first = out[0] if hands[u] is None else hands[u]
            cycle = bytes((first, (first + 1) % 3, (first + 2) % 3))
            assert out == (cycle * ((len(out) + 2) // 3))[: len(out)]
            hands[u] = (first + len(out)) % 3
        amounts[u] += grants.get(u, 0) + len(word) - 2 * len(out)
        total += len(out)
        for k, v in enumerate(near):
            seq = word.translate(LABELS, EXCEPT[k])
            if v == 40:
                exits[u] = len(seq)
            else:
                ix = roster[v][1].index(u) + 3
                assert seq == tapes.get(v, b"").translate(LABELS, EXCEPT[ix])
                sent[u, v] = len(seq)
        for i, v in enumerate(roster[u][1]):
            if v == -1:
                assert 3 + i not in directions
    return hands, amounts, exits, sent, total


def unpack(raw):
    return {int(u): bytes.fromhex(t) for u, t in raw.items()}


def contrast_columns(roster):
    """Difference between source lanes. Three real boundary differences suffice."""
    homes = sorted(u // 2 for u in roster if u % 2 == 0)
    near = {i: [v // 2 for v in roster[2 * i][0]] for i in homes}
    outlets = [i for i in homes if 20 in near[i]]
    assert len(outlets) == 3 and all(
        roster[2 * i + 1][0] == [v ^ 1 if v < 40 else 40 for v in roster[2 * i][0]]
        for i in homes
    )
    matrix = [[3 * (i == j) + near[i].count(j) for j in homes] for i in homes]
    columns = [solve(matrix, [int(i == j) for i in homes]) for j in outlets]
    assert all(c is not None for c in columns)
    return {i: tuple(c[k] for c in columns) for k, i in enumerate(homes)}


def audit():
    archive = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    surveys, rosters, full, slopes = {}, {}, {}, {}
    counts = Counter()
    for drain in MOUNTS:
        raw = archive[str(drain)]
        roster = {int(u): v for u, v in raw["roster"].items()}
        rosters[drain] = roster
        assert len(roster) == 38 and set(roster) == set(range(40)) - {
            2 * drain,
            2 * drain + 1,
        }
        cold = unpack(raw["cold"])
        start, ones, _, _, _ = read_books(
            cold, roster, dict.fromkeys(roster, None), dict.fromkeys(roster, 4), {}
        )
        assert all(x == 1 for x in ones.values()) and all(
            x is not None for x in start.values()
        )
        slopes[drain] = contrast_columns(roster)
        for su, words in raw["turns"].items():
            u = int(su)
            h, n, exits, edges, tot = read_books(
                unpack(words), roster, start, ones, {u: 3}
            )
            peers = tuple(roster[u][0])
            assert (
                u not in full
                and 40 not in peers
                and tot == 3
                and not any(exits.values())
            )
            assert h == start and set(peers) == {
                v for (t, v), num in edges.items() if num and t == u
            }
            assert all(n[v] == 1 + int(v in peers) for v in roster)
            full[u] = peers
        outlets = sorted(u for u, (peers, _) in roster.items() if 40 in peers)
        vals = {}
        for su, r in raw["sources"].items():
            u = int(su)
            t = unpack(r["words"])
            dose = r["dose"]
            h, n, exits, _, payments = read_books(t, roster, start, ones, {u: dose})
            assert dose == (162 if u // 2 == 0 else 6480)
            assert r["admissionEntry"] == len(cold[u])

            def ticks(word):
                return sum(len(word.translate(LABELS, EXCEPT[k])) for k in (3, 4, 5))

            assert r["clock"] == [ticks(cold[u]), ticks(cold[u]) + ticks(t[u])]
            assert h == start and n == ones and sum(exits.values()) == dose
            vals[u] = tuple(F(exits[j], dose) for j in outlets)
            counts.update(grants=dose, payments=payments, batches=1)
        surveys[drain] = {
            i // 2: tuple(a - b for a, b in zip(xs, vals[i + 1], strict=True))
            for i, xs in vals.items()
            if not i % 2
        }
        if drain == 19:
            assert vals[0] == tuple(F(x, 162) for x in (28, 26, 28, 26, 28, 26))
            assert vals[1] == tuple(F(x, 162) for x in (26, 28, 26, 28, 26, 28))
        for i, six in surveys[drain].items():
            assert six == tuple(v for z in slopes[drain][i] for v in (z, -z))
    assert counts["batches"] == 28 and set(full) == set(range(40))
    # This connected real response graph was assembled only from paid working triples.
    reached = {0}
    for _ in full:
        reached |= {v for u in reached for v in full[u]}
    assert reached == set(full)
    for u, peers in full.items():
        assert all(u in full[v] and u % 2 != v % 2 for v in peers)
        assert set(peers) == {v ^ 1 for v in full[u ^ 1]}

    target = surveys[19][0]
    for drain in MOUNTS:
        for j in range(6):
            # Different detectors may have completely independent gains at the three collectors.
            pred = sum(
                c
                * (
                    (surveys[19][i][j] if drain == 19 else 0)
                    - (surveys[m][i][j] if drain == m else 0)
                )
                for i, m, c in RECIPE
            )
            assert pred == (8 * target[j] if drain == 19 else 0)
    # Second held forecast permits direct contrasts between alternate collectors.
    shorter = ((2, 19, 16, -8), (6, 16, 15, 4), (7, 16, 15, 1), (12, 16, 15, -1))
    for drain in MOUNTS:
        for j in range(6):
            pred = sum(
                c
                * (
                    (surveys[a][i][j] if a == drain else 0)
                    - (surveys[b][i][j] if b == drain else 0)
                )
                for i, a, b, c in shorter
            )
            assert pred == (8 * target[j] if drain == 19 else 0)
    contrast = {
        m: {i: dot(row, (F(15, 2), -6) * 3) for i, row in surveys[m].items()}
        for m in MOUNTS
    }
    drifts = [contrast[19][i] - contrast[m][i] for i, m, _ in RECIPE]
    assert drifts == [0, 1, 2, 1, -2] and contrast[19][0] == F(1, 2)
    # This signed calibration attains the 0.4 lower bound on every comparison.
    sharp = {
        19: (F(103, 10), F(103, 10), F(199, 10)),
        16: (F(-81, 2), 0, 0),
        15: (F(-324, 95), 0, 0),
    }

    def lane(m, i):
        return dot(slopes[m][i], sharp[m])

    assert lane(19, 0) == F(1, 2)
    assert [lane(19, i) - lane(m, i) for i, m, _ in RECIPE] == [
        F(s, 5) for s in (2, -2, 2, 2, -2)
    ]
    # Compare every available pair at each proposed non-held home, allowing
    # that a home occupied by one collector works on the other two openings.
    count = 0
    for sites in combinations(range(1, 20), 3):
        constraints = []
        for i in sites:
            first, *others = [m for m in MOUNTS if i in slopes[m]]
            for second in others:
                row = [F(0)] * 9
                for m, sign in ((first, 1), (second, -1)):
                    start = 3 * MOUNTS.index(m)
                    row[start : start + 3] = [sign * v for v in slopes[m][i]]
                constraints.append(row)
        rhs = [0] * len(constraints) + [F(1, 2)]
        constraints.append((*slopes[19][0], 0, 0, 0, 0, 0, 0))
        gains = solve(constraints, rhs)
        assert gains is not None and [dot(row, gains) for row in constraints] == rhs
        count += 1
    assert count == 969
    return {
        "drifts": list(map(str, drifts)),
        "held": str(contrast[19][0]),
        "fourChanges": [str(contrast[a][i] - contrast[b][i]) for i, a, b, _ in shorter],
        "counts": dict(counts),
        "triples": count,
    }


def card(data):
    return {
        "label": "Test the source while moving the collector",
        "evidence": "event_balance/portable_charge/README.md",
        "substrate": "Use the prescribed whole Level 0 placements 1, 79 and 82. Four other homes supply five comparisons before reading home 0.",
        "observer": "The two registers at each funded home and the six working outlets of each collector",
        "clock": "At each source, a marked grant batch opens the test. Working observers count their own issues through clearance and a full return of their paying doors.",
        "reading": "The five comparisons predict home 0 for any fixed six outlet gains on each placement. A half-unit difference forces a change of at least 0.4 units in some comparison. An electric standard that travels between placements is still needed.",
        "values": [
            {"label": "Paid source batches", "value": str(data["counts"]["batches"])},
            {
                "label": "Changes on the signed meter",
                "value": ", ".join(data["drifts"]),
            },
            {"label": "Held source difference", "value": data["held"]},
            {
                "label": "Three-home controls admitting a half",
                "value": str(data["triples"]),
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(audit(), indent=2))
