"""Two tests on the same twelve-buyer surveys. No simulator date is a clock."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "experiments/tidal_shape/loops"
M = run_path(str(SOURCE / "source.py"))
RING = M["RING"]
DIGEST = "94771f254e68be2a7b9aab53bd2ebeee2f102cc73557afdb2c1bd34a26f0a463"


def read(row, kind):
    """Match each outgoing payment to the incoming event on that door by ordinal."""
    roster = {int(u): v for u, v in row["roster"].items()}
    trial = row[kind]
    first = {u: row["start"][u][2:] for u in trial["words"]}
    paid = set(RING)
    if kind == "collar":
        paid.update(j for i in RING for j in roster[i][0])
    assert len(paid) == (12 if kind == "collar" else 6)
    grants = dict.fromkeys(paid, 7)
    assert {int(u): v for u, v in trial["grants"].items()} == grants
    books = M["settle"](roster, row["sink"], dict(trial, opening=first), grants)
    ports = M["slots"](books, roster) if kind == "collar" else None
    stamps = []
    for u, v in ((27, 12), (12, 27)):
        c = row["start"][str(u)][0]
        events = []
        for incoming, peer in M["answer"](u, books[u], roster):
            c += incoming
            if peer == v and incoming == (u == 12):
                events.append(c)
        if u == 27:
            assert events[-1 if kind == "collar" else 16] < c
        stamps.append(events)
    return list(zip(*stamps, strict=True)), ports


def limits(record):
    choices = list(combinations(enumerate(record, 1), 2))
    # Bound the scale from the largest possible and smallest possible send gaps.
    high = max((Q(b - a, y - x + 1), i, j) for (i, (x, a)), (j, (y, b)) in choices)
    low = min(
        (Q(b - a, y - x - 1), i, j) for (i, (x, a)), (j, (y, b)) in choices if y > x + 1
    )
    return high, low


def feasible(record, bounds):
    """Produce and verify a weak endpoint. An edge a,b,c means date[b]-date[a]<=c."""
    edges = []
    for i, (small, large) in enumerate(bounds):
        for n in range(record[0][i], record[-1][i] + (i == 0)):
            x, y = (i, n), (i, n + 1)
            edges.extend(((x, y, large), (y, x, -small)))
    for x, y in record:
        edges.extend((((0, x + 1), (1, y), 0), ((1, y), (0, x), 0)))
    dates = {a: 0 for a, b, c in edges}
    for _ in range(len(dates)):
        changed = False
        for a, b, c in edges:
            if dates[b] > dates[a] + c:
                dates[b] = dates[a] + c
                changed = True
        if not changed:
            break
    assert all(dates[b] - dates[a] <= c for a, b, c in edges)
    for i, (small, large) in enumerate(bounds):
        ds = sorted(t for (side, _), t in dates.items() if i == side)
        gaps = [v - u for u, v in pairwise(ds)]
        assert (min(gaps), max(gaps)) == (small, large)
    assert all(dates[0, x] <= dates[1, y] <= dates[0, x + 1] for x, y in record)


def verify_link(label, collar, inside):
    assert len(collar) == 37
    assert all(a < c and b < d for (a, b), (c, d) in pairwise(collar))
    high, low = limits(collar)
    if label in ("A", "C"):
        offset = int(label == "C")
        assert collar[25:28] == [
            (173 - offset, 224),
            (176 - offset, 225),
            (179 - offset, 230),
        ]
        # Equal inferred ticks in the four echo intervals. Test the
        # worst allowed gain ratio at each reader independently.
        (x0, y0), (x1, y1), (x2, y2) = collar[25:28]
        contrast = Q((y2 - y1) * (x1 - x0 - 1), (y1 - y0) * (x2 - x1 + 1))
        assert contrast == Q(5, 2)
        assert contrast / Q(5, 4) ** 4 == Q(128, 125) > 1
        assert high == (Q(5, 4), 27, 28) and low == (Q(1, 2), 26, 27)
        endpoints = (((5, 5), (4, 10)), ((2, 5), (4, 4)))
        # Two different interventions from the same cut. Both clocks may change gain.
        assert [collar[j - 1] for j in (3, 6, 16)] == [
            (110 - offset, 161),
            (119 - offset, 169),
            (146 - offset, 197),
        ]
        assert [inside[j - 1] for j in (4, 7, 17)] == [
            (111 - offset, 161),
            (118 - offset, 169),
            (147 - offset, 196),
        ]
    else:
        assert label == "B"
        assert high[0] == 1 and low[0] == Q(5, 6)
        assert [collar[j - 1] for j in (32, 34, 35, 37)] == [
            (191, 242),
            (198, 247),
            (201, 250),
            (206, 256),
        ]
        endpoints = (((5, 5), (5, 6)), ((5, 6), (6, 6)))
    for x, y in endpoints:
        assert Q(x[1] * y[1], x[0] * y[0]) == high[0] / low[0]
        feasible(collar, (x, y))
    print(label, "27 to 12. Product of clock spreads strictly above", high[0] / low[0])


def alternating(ports, parity):
    """Collect local gaps directly from the two occurrences of each edge."""
    coeff = Counter()
    for i, u in enumerate(RING):
        prev, nxt = RING[i - 1], RING[(i + 1) % 6]
        side = 0 if u % 2 == parity else 1
        a, b = ports[u, prev][side], ports[u, nxt][side]
        if parity == 0:
            a, b = b, a
        for k in range(min(a, b), max(a, b)):
            coeff[u, k] = 1 if a > b else -1
    return coeff


def verify_cycles(panels):
    for name, panel in panels.items():
        t, s = (alternating(panel, p) for p in (0, 1))
        assert t.keys().isdisjoint(s)
        assert Counter(t.values()) == ({1: 4, -1: 4} if name == "B" else {1: 2, -1: 5})
        assert Counter(s.values()) == {1: 4, -1: 5}
        assert {k: v for (u, k), v in t.items() if u == 12} == (
            {0: 1, 1: 1} if name == "B" else {1: -1}
        )
        assert {k: v for (u, k), v in s.items() if u == 12} == {3: -1, 4: -1}
        # Check cancellation of every additive sender and receiver cost.
        for p in (0, 1):
            for pos in (0, 1):
                terms = Counter()
                for i, u in enumerate(RING):
                    if u % 2 == p:
                        for step in (-1, 1):
                            v = RING[(i + step) % 6]
                            terms[(u, v)[pos]] += step
                assert not any(terms.values())
    assert panels["A"] == panels["C"]
    for r in (Q(1), Q(9, 8), Q(1151387, 10**6), Q(1151388, 10**6), Q(6, 5)):
        diff = (5 - 2 * r) * (5 - 4 * r) - 4 * (r - 1) * (5 * r - 4)
        assert diff == 3 * (3 + 2 * r - 4 * r * r)
        assert (diff > 0) == (r <= Q(1151387, 10**6))
    print(
        "Independent alternating contrasts. Threshold strictly between 1.151387 and 1.151388."
    )


def uniform(row, kind):
    """Construct a constant link-time witness from sorted priorities.

    This checks inequalities against the delivered words. Dates here merely
    witness an ordering and are not used to interpret anyone's credit clock.
    """
    roster = {int(u): v for u, v in row["roster"].items()}
    trial = row[kind]
    books = {int(u): bytes.fromhex(w) for u, w in trial["words"].items()}
    dates = {u: [] for u in books}
    # Group consecutive identical-lane services exactly as in the archive
    # replay. The construction needs no equality of fractional positions.
    state = {int(u): list(row["start"][u][2:]) for u in trial["words"]}
    for u, n in trial["grants"].items():
        state[int(u)][0] += n
    idle, h, loss = 0, 0, 0
    while idle < 2:
        idle += 1
        for u, record in state.items():
            if u % 2 == h % 2:
                continue
            for k in range(min(3, record[0] - 1)):
                idle = 0
                slot = record[1]
                record[0] -= 1
                record[1] = (slot + 1) % 3
                offset = 3 * u + k
                assert 0 <= offset < 2000
                sent = 4000 * h + offset
                dates[u].append((sent, slot))
                v = roster[u][0][slot]
                if v == row["sink"]:
                    loss += 1
                    continue
                assert u % 2 != v % 2
                state[v][0] += 1
                dates[v].append((sent + 2000, 3 + roster[v][1].index(u)))
        h += 1
    assert loss == trial["loss"]
    for u, d in dates.items():
        assert len(set(t for t, k in d)) == len(d)
        assert bytes(k for t, k in sorted(d)) == books[u]


def main():
    raw = decompress((SOURCE / "source.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    panels = {}
    for label in "ABC":
        row = data[M[label]]
        for kind in ("collar", "inside", "two"):
            uniform(row, kind)
        assert row["start"]["18"][0] == 57
        assert row["start"]["27"][0] == (103 if label == "C" else 104)
        assert row["start"]["12"][0] == (153 if label == "B" else 152)
        collar, panels[label] = read(row, "collar")
        inside, _ = read(row, "inside")
        verify_link(label, collar, inside)
    verify_cycles(panels)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
