"""Check individual paid contacts, the common probe, and all collision-free service orders."""

from collections import Counter, defaultdict
from functools import cache
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
CROSS = (
    LAW
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products/crossover"
)
RING = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)
CATCH = (33358343, 33363974)
CALL = (33358338, 33363971)
CLOSE, REPORT = 32670723, 32670726
S, A, B = RING[2], RING[1], RING[3]
OPEN = (0, 0, 2, 2, 0, 0)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def census(rim, chart):
    sites = [*RING, *rim]
    doors = [tuple(sites.index(v) for v in chart[u]) for u in RING]

    @cache
    def outcomes(hands, left, right):
        if left >= 6 and right >= 6:
            return frozenset([(left, right)])
        results = set()
        for i, u in enumerate((left, right)):
            if u >= 6:
                continue
            v = doors[u][hands[u]]
            if v == (left, right)[1 - i]:
                continue
            advance = hands[:u] + ((hands[u] + 1) % 3,) + hands[u + 1 :]
            following = (v, right) if i == 0 else (left, v)
            results.update(outcomes(advance, *following))
        return frozenset(results)

    swappable = Counter()
    for k in product(range(3), repeat=5):
        # The common source's two initial issues take its ready door from 2 to 1.
        hands = (*k[:2], 1, *k[2:])
        cases = outcomes(hands, 1, 3)
        reversible = [(a, b) for a, b in cases if a < b and (b, a) in cases]
        assert len(reversible) <= 1
        for a, b in reversible:
            swappable[rim[a - 6], rim[b - 6]] += 1
    assert sum(swappable.values()) == 43 and swappable[CATCH] == 40
    return swappable


def decode(row, chart, priority, arm, tags, target):
    real = arm in ("AB", "BA")
    assert row["birth"] == ([S, S] if real else list(CATCH))
    assert row["start"] == (7 if real else 0)
    assert row["credits"] == ([0, 0, 1, 1, 0, 2] if real else [0] * 6)
    child = (A, B)
    predicted = [1 + int(u in child) for u in RING] + [0] * 6
    if real:
        assert row["holdingsAfterBirth"] == predicted
    start = row["start"]
    ownership = [A, B]
    bits = {"clear": (0, 0), "marked": (1, 2), "swapped": (2, 1)}[tags]
    mask = defaultdict(int)
    if real:
        mask[A], mask[B] = bits
    else:
        mask[CATCH[0]] = bits[0] | bits[1]
        mask[CATCH[1]] = bits[0 if arm.endswith("AB") else 1]
    initial = Counter(dict(zip(RING, OPEN, strict=True)))
    for j in range(2):
        initial[CATCH[j]] = chart[CATCH[j]].index(RING[j + 1])
        initial[CALL[j]] = chart[CALL[j]].index(CATCH[j])
    initial[CLOSE] = chart[CLOSE].index(REPORT)
    credit, version, ordinal = Counter(), Counter(), Counter()
    raw, dated, events = defaultdict(list), defaultdict(list), []
    science_cut = None
    for j, page in enumerate(row["words"]):
        if j == start:
            science_cut = (
                credit.copy(),
                version.copy(),
                ordinal.copy(),
                dict(initial),
                dict(mask),
            )
        parts = [(int(u), w) for u, tape in page.items() for w in bytes.fromhex(tape)]
        assert len(parts) == 2
        ((u, issue),) = [p for p in parts if (p[1] & 7) < 3]
        ((v, receipt),) = [p for p in parts if (p[1] & 7) >= 3]
        side = issue & 7
        assert initial[u] == side and chart[u][side] == v
        assert receipt == (issue & ~7) | (
            3 + sorted(chart[v], reverse=not priority).index(u)
        )
        assert issue >> 3 == mask[u]
        mask[v] |= mask[u]
        initial[u] = (side + 1) % 3
        ordinal[u, v] += 1
        event = (
            u,
            v,
            ordinal[u, v],
            credit[u],
            version[u],
            credit[v] + 1,
            version[v] + 1,
            issue >> 3,
        )
        credit[v] += 1
        version[u] += 1
        version[v] += 1
        events.append(event)
        if j < start:
            raw[u].append(issue)
            raw[v].append(receipt)
            dated[u].append(event)
            dated[v].append(event)
            if j < 2:
                assert (u, v) == (S, child[j])
            else:
                assert u in ownership
                ownership[ownership.index(u)] = v
                assert ownership[0] != ownership[1]
    if real:
        assert ownership == (list(reversed(CATCH)) if arm == "AB" else list(CATCH))
    suffix = events[start:]
    assert suffix[0][:2] == (CALL[target], CATCH[target]) and suffix[0][-1] == 0
    assert suffix[1][:2] == (CATCH[target], RING[target + 1])
    assert suffix[-1][:2] == (CLOSE, REPORT)
    assert suffix[-2][1] == (REPORT if real else CATCH[target])
    assert suffix[-1][5] == (2 if real else 1)
    return raw, dated, science_cut, suffix


def measure():
    archive = load(HERE / "books.json.gz")
    chart = {int(u): vs for u, vs in archive["chart"].items()}
    old = load(CROSS / "books.json.gz")
    assert all(
        chart[u] == old["groups"][0]["roster"][str(u)][0] for u in (*RING, *CATCH)
    )
    openings = census(old["rim"], chart)
    expected = set(
        product(
            range(2),
            ("AB", "BA", "directAB", "directBA"),
            ("clear", "marked", "swapped"),
            range(2),
        )
    )
    runs = {}
    for key, row in archive["trials"].items():
        r, arm, tags, t = key.split("/")
        cfg = (int(r), arm, tags, int(t))
        runs[cfg] = decode(row, chart, *cfg)
    assert set(runs) == expected
    for r, t in product(range(2), repeat=2):
        ab, ba = (runs[r, arm, "clear", t] for arm in ("AB", "BA"))
        assert {u for u in chart if ab[0][u] != ba[0][u]} == {S}
        assert {u for u in chart if ab[1][u] != ba[1][u]} == {S, A, B}
        assert ab[2] == ba[2] and ab[3] == ba[3]
        for arm in ("AB", "BA"):
            for tags, bits in (
                ("clear", (0, 0)),
                ("marked", (1, 2)),
                ("swapped", (2, 1)),
            ):
                probe = runs[r, arm, tags, t][3]
                direct = runs[r, "direct" + arm, tags, t][3]
                output = bits[0] | bits[1] if t == 0 else bits[int(arm == "BA")]
                assert probe[1][-1] == direct[1][-1] == output
                assert [e[:2] for e in probe] == [e[:2] for e in ab[3]]
    return openings, runs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check individual payments.")
    openings, _ = measure()
    print(
        "48 native trials checked; opposite separated assignments by terminal pair:",
        openings,
    )
