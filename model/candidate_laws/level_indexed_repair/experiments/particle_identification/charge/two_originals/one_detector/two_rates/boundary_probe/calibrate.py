"""Fit a grounded ternary reading at ten sources and score the reserved records."""

from collections import Counter, defaultdict
import gzip
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STANDARDS = {4: 2, 6: 1, 12: 0, 34: 0}
CAL = sorted(set(STANDARDS) | {5, 8, 9, 21, 24, 27})
MATCHES = ((5, 12), (6, 8), (9, 21), (9, 24), (9, 27))


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def basis(doors):
    n = len(doors)
    rows = []
    for neighbours in doors:
        row = [0] * n
        for v in neighbours:
            if v < n:
                row[v] = (row[v] + 1) % 3
        rows.append(row)
    pivots = []
    for j in range(n):
        i = len(pivots)
        k = next((k for k in range(i, n) if rows[k][j]), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        rows[i] = [(x * rows[i][j]) % 3 for x in rows[i]]  # inverse equals itself in F3
        for k, row in enumerate(rows):
            if k != i:
                rows[k] = [
                    (x - row[j] * v) % 3 for x, v in zip(row, rows[i], strict=True)
                ]
        pivots.append(j)
    assert len(pivots) == 30 and n == 38
    free = sorted(set(range(n)) - set(pivots))
    vectors = []
    for j in free:
        w = [0] * n
        w[j] = 1
        for i, k in enumerate(pivots):
            w[k] = -rows[i][j] % 3
        assert all(
            sum(w[v] for v in neighbours if v < n) % 3 == 0 for neighbours in doors
        )
        vectors.append(w)
    return vectors


def counts(arm, length):
    return tuple(
        sum(w % 8 >= 3 for w in bytes.fromhex(step.get("11", "")))
        for step in arm["steps"][:length]
    )


def fit(doors, records):
    # This function never receives a held book or an unsigned donor's label.
    assert sorted(records) == CAL
    for u, v in MATCHES:
        assert counts(records[u], 14) == counts(records[v], 14)
    columns = list(zip(*basis(doors), strict=True))
    family = []
    for coefficients in product(range(3), repeat=8):

        def value(at):
            return (
                sum(a * b for a, b in zip(coefficients, columns[at], strict=True)) % 3
            )

        if all(value(h) == s for h, s in STANDARDS.items()):
            family.append(tuple(value(h) for h in range(38)))
    assert len(family) == len(set(family)) == 243
    pool = family
    for (u, v), size in zip(MATCHES, (81, 27, 9, 3, 1), strict=True):
        pool = [w for w in pool if w[u] == w[v]]
        assert len(pool) == size
    return pool[0], family


def pure(family, groups):
    return [
        w for w in family if all(len({w[u] for u in sites}) == 1 for sites in groups)
    ]


def groups_for(profiles):
    groups = defaultdict(list)
    for u, profile in profiles.items():
        groups[profile].append(u)
    return list(groups.values())


def independent_assay(w, doors):
    experiments = next(p for p in HERE.parents if p.name == "experiments")
    reader = run_path(
        str(
            experiments
            / "local_service/screening/neutral_field/probe/fixed_sites/blind_meter/donors/read.py"
        )
    )
    public = reader["load"]("books")
    assert public["doors"] == doors
    answers = reader["decode"](doors, public["trials"])
    # The original donor key enters only after its witness trains are scored.
    key = reader["load"]("sealed")["trials"]
    assert {r["donor"] for r in key} == {None, *range(38)}
    for measured, entry in zip(answers, key, strict=True):
        u = entry["donor"]
        assert measured["signedTernary"] % 3 == (0 if u is None else w[u])


def main():
    geometry = load("books.json.gz")[0]
    doors = [[38 if v == 40 else v for v in ns] for ns in geometry["doors"][:38]]
    forward, reverse = load("buyer.json.gz")
    assert not forward["reverse"] and reverse["reverse"]
    w, family = fit(doors, {u: forward["cases"][str(u)]["retained"] for u in CAL})
    all_sites = sorted(map(int, reverse["cases"]))
    held = sorted(set(all_sites) - set(CAL))
    assert [(u, w[u]) for u in held] == [
        (1, 0),
        (10, 2),
        (15, 0),
        (16, 0),
        (19, 0),
        (25, 0),
        (29, 0),
        (30, 1),
        (32, 0),
    ]
    independent_assay(w, doors)

    for panel in (reverse, forward):
        profiles = {
            u: counts(panel["cases"][str(u)]["retained"], 14) for u in all_sites
        }
        cohorts = groups_for(profiles)
        assert len(cohorts) == 10 and pure(family, cohorts) == [w]
        assert sum(len(g) for g in cohorts if len(g) > 1) == 14
        assert {u for u in held if profiles[u] in {profiles[v] for v in CAL}} == {
            25,
            32,
        }
        unseen = [
            (u, v)
            for u, v in combinations(all_sites, 2)
            if (u in held or v in held) and w[u] != w[v]
        ]
        assert (
            len(unseen) == 53 and sum(u in held and v in held for u, v in unseen) == 15
        )
        assert all(profiles[u] != profiles[v] for u, v in unseen)
        assert {(u, v) for u, v in unseen if profiles[u][:-1] == profiles[v][:-1]} == {
            (10, 16),
            (10, 19),
        }
        left = tuple(a - b for a, b in zip(profiles[6], profiles[9], strict=True))
        right = tuple(a - b for a, b in zip(profiles[12], profiles[16], strict=True))
        assert left == right == (0,) * 11 + (2, -1, -1)
        assert (w[6] - w[9]) % 3 != (w[12] - w[16]) % 3
        # Minimum with the four standards fixed. Each fresh source can give
        # at most one additional independent within-signature equality. The
        # only nonsingleton cohorts anchored by the four each have size two.
        assert sorted(len(g) for g in cohorts if set(g) & STANDARDS.keys()) == [
            1,
            1,
            2,
            2,
        ]
        parked = groups_for(
            {u: counts(panel["cases"][str(u)]["parked"], 19) for u in all_sites}
        )
        choices = pure(family, parked)
        assert len(choices) == 9 and w in choices
        assert sum(len({v[u] for v in choices}) == 1 for u in all_sites) == 13
        assert Counter(w[g[0]] for g in cohorts) == {0: 6, 1: 2, 2: 2}
    print(
        "Four signed standards: 243 grounded meters. Five unsigned repeated readings select one."
    )
    print(
        "Reserved 9 donors: 53 unlike-sign comparisons separated at 14 purchases; two fail at 13."
    )
    print(
        "Separate 38-donor plus blank assay passed. Parked calibration retains nine meters."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
