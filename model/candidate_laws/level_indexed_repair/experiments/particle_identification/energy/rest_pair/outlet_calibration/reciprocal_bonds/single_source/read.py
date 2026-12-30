"""Infer a positive source from five corrected, locally signed readings."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOND = run_path(str(HERE.parent / "read.py"))
STOPS = run_path(str(HERE.parents[1] / "third_read.py"))
REF = BOND["REF"]
CREW, A, B, DOSE = (BOND[k] for k in ("CREW", "A", "B", "DOSE"))
OUT = (32670721, 32674315, 32676889)
AMOUNTS = (3, 7, 2, 5, 1, 4, 7, 1, 3, 6, 2, 5, 4)


def outlets_from_drives(roster, exits, warm, data, previous):
    assert set(data["drives"]) == {"32670726", "32676864", "32676866"}
    for source, trial in data["drives"].items():
        assert trial["admissions"] == [
            [int(source), len(data["warm"][source]) // 2, DOSE]
        ]
    drives = {int(u): (x["paid"], x["final"]) for u, x in data["drives"].items()}
    for name, site in (("A", A), ("B", B)):
        row = previous["period"][name]
        drives[site] = row["observations"], row["final"]
    greens = {}
    for site, (raw, end) in drives.items():
        assert REF["survey"](end, roster) == warm
        paid = BOND["tickets"](roster, raw)
        greens[site] = {}
        for u in CREW:
            counts = [paid[u, v] for v in roster[u][0]]
            assert len(set(counts)) == 1
            assert sum(counts) - sum(paid[v, u] for v in roster[u][0]) == DOSE * (
                u == site
            )
            greens[site][u] = F(counts[0], DOSE)
    fields = []
    for outlet in OUT:
        adjacent = [u for u in CREW if outlet in roster[u][0]]
        field = {v: F(v == outlet) for v in exits}
        field.update({u: sum(greens[s][u] for s in adjacent) for u in CREW})
        assert all(3 * field[u] == sum(field[v] for v in roster[u][0]) for u in CREW)
        fields.append(field)
    return fields


def observe(roster, bonds, outlets, before, after, paid):
    """The five counters and the two door surveys determine the returned vector."""
    old = REF["survey"](before, roster)
    new = REF["survey"](after, roster)
    raw, corrected = [], []
    for (u, v), field in zip(BOND["BONDS"], bonds, strict=True):
        words = bytes.fromhex(paid.get(str(u), ""))
        net = words.count(roster[u][0].index(v)) - words.count(
            3 + roster[u][1].index(v)
        )
        raw.append(net)
        corrected.append(BOND["corrected"]((u, v), field, roster, old, new, net))
    for receiver, field in zip(OUT, outlets, strict=True):
        words = bytes.fromhex(paid.get(str(receiver), ""))
        assert all(w in range(3, 6) for w in words)
        count = len(words)
        raw.append(count)
        corrected.append(DOSE * (count + REF["correction"](field, roster, old, new)))
    return tuple(raw), tuple(corrected)


def fit(values, columns):
    """All single-source (address, positive strength) candidates, without admissions."""
    choices = []
    for u, column in columns.items():
        pivot = next(i for i, weight in enumerate(column) if weight)
        scale = F(values[pivot], column[pivot])
        if scale > 0 and all(
            x == scale * h for x, h in zip(values, column, strict=True)
        ):
            choices.append((u, scale))
    return choices


def all_outlet_designs(roster, exits):
    """Solve the observed local averaging rule with each collector set to one."""
    exits = sorted(exits)
    matrix = [
        [F(3 * (u == v) - (v in roster[u][0])) for v in CREW]
        + [F(v in roster[u][0]) for v in exits]
        for u in CREW
    ]
    for i in range(len(CREW)):
        pivot = matrix[i][i]
        assert pivot
        matrix[i] = [v / pivot for v in matrix[i]]
        for j in range(len(CREW)):
            if i != j and matrix[j][i]:
                amount = matrix[j][i]
                matrix[j] = [
                    x - amount * v for x, v in zip(matrix[j], matrix[i], strict=True)
                ]
    return {
        out: {u: matrix[i][len(CREW) + k] for i, u in enumerate(CREW)}
        for k, out in enumerate(exits)
    }


def assess_design(roster, exits, bonds, fields, columns):
    possible = all_outlet_designs(roster, exits)
    assert all(
        possible[v][u] == h[u] for v, h in zip(OUT, fields, strict=True) for u in CREW
    )
    success = []
    for n in range(4):
        for group in combinations(sorted(exits), n):
            vectors = {
                u: tuple(h[u] for h in bonds) + tuple(possible[v][u] for v in group)
                for u in CREW
            }
            # Positive proportionality, retaining the sign of the first nonzero coordinate.
            rays = {
                tuple(x / abs(next(t for t in c if t)) for x in c)
                for c in vectors.values()
            }
            if len(rays) == len(CREW):
                success.append(group)
    assert (
        len(success) == 2
        and all(len(group) == 3 for group in success)
        and OUT in success
    )
    two = {u: c[:2] for u, c in columns.items()}
    ambiguous = next((u, fit(c, two)) for u, c in two.items() if len(fit(c, two)) > 1)
    minima = {}
    for site, column in columns.items():
        scores = {}
        for u, v in combinations_with_replacement(CREW, 2):
            if u == v == site:
                continue
            difference = max(
                abs(x - (y + z) / 2)
                for x, y, z in zip(column, columns[u], columns[v], strict=True)
            )
            scores[u, v] = difference
        assert len(scores) == 90
        gap = min(scores.values())
        minima[site] = (gap, [pair for pair, value in scores.items() if value == gap])
    assert min(value for value, _ in minima.values()) == 90
    assert minima[A][0] == 280 and (32676866, 32676893) in minima[A][1]
    assert minima[B][0] == 475 and (B, 32674335) in minima[B][1]
    # The same two receivers expose A and B as opposite strict extremes.
    assert min(c[4] for c in columns.values()) > 0
    off_a = {u: 266 * c[3] - c[4] for u, c in columns.items() if u != A}
    off_b = {u: 1541 * c[4] - 14 * c[3] for u, c in columns.items() if u != B}
    assert min(off_a.values()) == off_a[32670726] == 28
    assert min(off_b.values()) == off_b[32674335] == 56448
    ratios = {u: c[3] / c[4] for u, c in columns.items()}
    assert ratios[A] == F(1, 266) and min(r for u, r in ratios.items() if u != A) == F(
        1, 238
    )
    assert ratios[B] == F(1541, 14) and max(
        r for u, r in ratios.items() if u != B
    ) == F(197, 14)
    # Some equal positive pairs imitate a single of a different total size.
    aliases = {}
    for u, v in combinations(CREW, 2):
        half = tuple((y + z) / 2 for y, z in zip(columns[u], columns[v], strict=True))
        found = fit(half, columns)
        if found:
            aliases[u, v] = found
    assert aliases == {
        (32670726, 32676866): [(32670725, F(3, 2))],
        (32674307, 32674335): [(32674328, F(3, 2))],
        (32674328, B): [(32674335, F(3, 2))],
    }
    return success, ambiguous, minima


def weighted_alternative(roster, exits, previous, neighbour, columns):
    """Keep every native V/Z reading, assigning B half the pooled work unit."""
    compensator = 32674332
    assert compensator != OUT[2] and {32674315, 32674325, compensator} <= exits
    h = dict.fromkeys(roster, F(1))
    h[B] = F(1, 2)
    h[32674315] = h[32674325] = F(1, 4)
    h[compensator] = F(3, 2)
    assert all(3 * h[u] == sum(h[v] for v in roster[u][0]) for u in CREW)
    cases = {
        A: previous["period"]["A"]["observations"],
        B: previous["period"]["B"]["observations"],
    }
    cases.update({int(u): item["paid"] for u, item in neighbour["periods"].items()})
    for site, raw in cases.items():
        sent = BOND["tickets"](roster, raw)
        counts = {v: sum(sent[u, v] for u in CREW) for v in exits}
        assert sum(h[v] * n for v, n in counts.items()) == DOSE * h[site]
        assert (counts[OUT[1]], counts[OUT[2]]) == columns[site][3:]
    assert columns[A][3:] == (6, 1596) and columns[B][3:] == (1541, 14)
    for mode in ("flight", "local"):
        for arm in ("", "A", "B", "AB"):
            item = previous["singles"][mode + "/" + arm]
            old = REF["survey"](item["initial"], roster)
            new = REF["survey"](item["final"], roster)
            counted = BOND["tickets"](roster, item["observations"])
            paid = sum(h[v] * n for (u, v), n in counted.items() if v in exits)
            assert paid + REF["correction"](h, roster, old, new) == ("A" in arm) + F(
                "B" in arm, 2
            )


def check(key, data, reciprocal, previous, original, dividends):
    roster = {int(k): v for k, v in previous["roster"].items()}
    exits, _ = REF["interfaces"](roster)
    assert data["start"] == reciprocal["start"] == previous["warm_survey"]
    assert data["warm"] == reciprocal["warm"] == previous["warm"]
    warm = REF["survey"](data["start"], roster)
    bonds = BOND["calibration"](reciprocal, roster, warm, exits)
    fields = outlets_from_drives(roster, exits, warm, data, previous)
    columns = {u: tuple(DOSE * h[u] for h in bonds + fields) for u in CREW}
    assert all(h.denominator == 1 for c in columns.values() for h in c)
    results = []
    for trial in data["trials"]:
        _, v = observe(
            roster, bonds, fields, data["start"], trial["final"], trial["paid"]
        )
        results.append((v, fit(v, columns)))
    assert len(results) == 18
    expected = [{u: n} for u, n in zip(CREW, AMOUNTS, strict=True)]
    expected.extend(
        [{}, {A: 2}, {32676866: 1, 32676893: 1}, {B: 2}, {B: 1, 32674335: 1}]
    )
    for trial, (v, found), load in zip(data["trials"], results, expected, strict=True):
        assert trial["admissions"] == [
            [u, len(data["warm"][str(u)]) // 2, n] for u, n in sorted(load.items())
        ]
        assert v == tuple(
            sum(n * columns[u][i] for u, n in load.items()) for i in range(5)
        )
        assert found == (list(load.items()) if len(load) < 2 else [])
        BOND["tickets"](roster, trial["paid"])
    gaps = [
        max(abs(a - b) for a, b in zip(results[i][0], results[i + 1][0], strict=True))
        for i in (14, 16)
    ]
    assert gaps == [560, 950]
    readings = {}
    REF["check"](previous, original)
    for mode in ("flight", "local"):
        for arm in ("", "A", "B", "AB"):
            shot = previous["singles"][mode + "/" + arm]
            raw, v = observe(
                roster,
                bonds,
                fields,
                shot["initial"],
                shot["final"],
                shot["observations"],
            )
            assert v == tuple(
                sum(columns[{"A": A, "B": B}[s]][i] for s in arm) for i in range(5)
            )
            if arm != "AB":
                assert fit(v, columns) == ([({"A": A, "B": B}[arm], 1)] if arm else [])
            if mode == "flight":
                readings[arm or "blank"] = raw, v
    for site, panels in dividends.items():
        instance = panels[key]
        STOPS["check"](instance, previous, original, site)
        for name, s in instance["cases"].items():
            raw, v = observe(
                roster, bonds, fields, s["start"], s["final"], s["observations"]
            )
            assert fit(v, columns) == ([] if name == "blank" else [(site, 1)])
            if name != "blank":
                readings[f"{site}/{name}"] = raw, v
    design = assess_design(roster, exits, bonds, fields, columns)
    adjacent = REF["load"](HERE.parents[1] / "adjacent.json.gz")[key]
    weighted_alternative(roster, exits, previous, adjacent, columns)
    if key == "0/0":
        for label, (raw, v) in readings.items():
            print(label, "raw", raw, "corrected", tuple(map(int, v)))
        print("Successful outlet triples", design[0])
        print("Ambiguity with only the bonds", design[1])
        print(
            "Nearest half-pair separations",
            {u: str(gap) for u, (gap, _) in design[2].items()},
        )
        print("Smallest native double/nearest split differences", gaps)
    return columns


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    load = REF["load"]
    data = load(HERE / "books.json.gz")
    reciprocal = load(HERE.parent / "books.json.gz")
    previous = load(HERE.parents[1] / "books.json.gz")
    original = load(HERE.parents[2] / "reset.json.gz")
    dividends = {int(u): v for u, v in load(HERE.parents[1] / "stops.json.gz").items()}
    dividends[32676871] = load(HERE.parents[1] / "third.json.gz")
    assert set(data) == set(reciprocal) == set(previous) == {"0/0", "1/0", "0/1", "1/1"}
    reference = None
    for key, panel in data.items():
        columns = check(
            key, panel, reciprocal[key], previous[key], original[int(key[0])], dividends
        )
        if reference is None:
            reference = columns
        assert columns == reference
    print(
        "All thirteen held positions and doses identified. Each of 1,170 nontrivial half-pairs is distinct from its full-source target."
    )


if __name__ == "__main__":
    main()
