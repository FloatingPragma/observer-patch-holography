"""Decode common scans, their first divergent tickets and all grounded binary/ternary channels."""

import argparse
from collections import Counter
import gzip
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE))
from signed_parity import decode, parity_basis  # noqa: E402
from meter import inventory, measure, reports  # noqa: E402
from verify import contacts  # noqa: E402

PATHS = BASE.parent / "paths"
sys.path.insert(0, str(PATHS))
follow = runpy.run_path(str(PATHS / "check.py"))["measured_path"]


def ternary(doors):
    """RREF over F3. Ground the collector and normalize each free coordinate to one."""
    n = len(doors)
    rows = [[sides.count(v) % 3 for v in range(n)] for sides in doors]
    pivots = []
    for k in range(n):
        i = len(pivots)
        j = next((r for r in range(i, n) if rows[r][k]), None)
        if j is None:
            continue
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [(x * rows[i][k]) % 3 for x in rows[i]]
        for r in range(n):
            if r != i:
                c = rows[r][k]
                rows[r] = [(a - c * b) % 3 for a, b in zip(rows[r], rows[i])]
        pivots.append(k)
    basis = {}
    for f in sorted(set(range(n)) - set(pivots)):
        w = [0] * (n + 1)
        w[f] = 1
        for i, k in enumerate(pivots):
            w[k] = -rows[i][f] % 3
        assert all(sum(w[v] for v in sides) % 3 == 0 for sides in doors)
        offsets = [
            [0, (w[u] - w[a]) % 3, (2 * w[u] - w[a] - w[b]) % 3]
            for u, (a, b, _) in enumerate(doors)
        ]
        assert all(
            (offsets[u][(j + 1) % 3] - offsets[u][j] + w[v] - w[u]) % 3 == 0
            for u, sides in enumerate(doors)
            for j, v in enumerate(sides)
        )
        basis[f] = (w, offsets)
    assert list(basis) == inventory(doors)[0] and len(basis) == 8
    return basis


def distinguish(left, right, doors):
    """Relative local ordinals count only tickets after the blind source window."""
    visits = Counter()
    edges = Counter()
    for scan, (a, b) in enumerate(zip(left, right, strict=True), 1):
        for hop, (x, y) in enumerate(zip(a, b), 1):
            u = x // 3
            assert u == y // 3
            v = doors[u][x % 3]
            if x != y:
                results = []
                for code in (x, y):
                    dest = doors[u][code % 3]
                    results.append(
                        dict(
                            side=code % 3,
                            payee=dest,
                            edgeOrdinal=edges[u, dest] + 1,
                            payeeProbeCredit=visits[dest] + 1
                            if dest < len(doors)
                            else None,
                        )
                    )
                return dict(
                    probe=scan,
                    hop=hop,
                    payer=u,
                    payerProbeCredit=visits[u],
                    branches=results,
                    flightLengths=[len(a), len(b)],
                )
            edges[u, v] += 1
            visits[v] += 1
        assert a == b
    return None


def pairs(doors, basis):
    binary = parity_basis(doors)["siteSignatures"]
    q = inventory(doors)[1]
    n = len(doors)
    old = {(binary[u], q[u]): u for u in range(n)}
    vectors = [tuple(w[u] for w, _ in basis.values()) for u in range(n)]
    singles = {(binary[u], vectors[u]) for u in range(n)}
    blank = (0, (0,) * len(basis))
    doubles = {}
    for a, b in combinations_with_replacement(range(n), 2):
        key = (
            binary[a] ^ binary[b],
            tuple((x + y) % 3 for x, y in zip(vectors[a], vectors[b])),
        )
        assert key not in doubles
        doubles[key] = (a, b)
    assert len(singles) == 38 and len(doubles) == 741
    assert blank not in singles and blank not in doubles and singles.isdisjoint(doubles)
    small, full = [], []
    for a, b in combinations(range(n), 2):
        word = binary[a] ^ binary[b]
        single = old.get((word, (q[a] + q[b]) % 3))
        if single is None:
            continue
        small.append([single, a, b])
        if all(
            (x + y - z) % 3 == 0
            for x, y, z in zip(vectors[a], vectors[b], vectors[single])
        ):
            full.append([single, a, b])
    assert (
        small
        == json.loads((HERE.parent / "readings.json").read_text())[
            "predictedSinglePairMatches"
        ]
    )
    return dict(
        distinctPairs=n * (n - 1) // 2,
        doubleAtOneSite=n,
        distinctFullDoubleSignatures=len(doubles),
        doubleMatchesBlank=blank in doubles,
        distinctSignaturesThroughTwo=len(singles) + len(doubles) + 1,
        previousMatches=len(small),
        allChannelMatches=full,
    )


def scan(data):
    out = {}
    for name, p in data.items():
        d = p["doors"]
        basis = ternary(d)
        sites = set(range(len(d)))
        before = reports(p["before"], sites, False)
        paths = {}
        cuts = {}
        values = {}
        for arm, flights in p["after"].items():
            paths[arm] = [follow(f, d, p["priority"]) for f in flights]
            after = reports(flights, sites, True)
            assert set(before) == set(after) == sites
            cuts[arm] = after
            prior = decode(d, [dict(before=p["before"], after=flights)])[0]
            trits = {
                str(f): measure(before, after, offsets)["sign"]
                for f, (_, offsets) in basis.items()
            }
            values[arm] = dict(
                frozenBinary=prior["parityWord"],
                frozenTernary=prior["signedTernary"],
                trits=trits,
            )
        rival = {}
        for a, b in combinations(sorted(paths), 2):
            rival[a + b] = dict(
                first=distinguish(paths[a], paths[b], d),
                differentCutSides=[
                    u for u in sorted(sites) if cuts[a][u] != cuts[b][u]
                ],
            )
        out[name] = dict(readings=values, comparisons=rival, everyPair=pairs(d, basis))
    return out


def audit(public, sealed, readings):
    for name, p in public.items():
        hidden = sealed[name]
        d, pr = p["doors"], p["priority"]
        basis = ternary(d)

        def check(tape, hands, grants):
            counts = contacts(tape, d, pr, hands)
            assert all(
                sum(c[:3]) - sum(c[3:]) == grants.get(u, 0)
                for u, c in enumerate(counts)
            )
            assert sum(
                c[j]
                for u, c in enumerate(counts)
                for j, v in enumerate(d[u])
                if v == len(d)
            ) == sum(grants.values())

        hands = hidden["preparedHands"].copy()
        check(hidden["opening"], hands, dict.fromkeys(range(len(d)), 3))
        for flight in p["before"]:
            check(flight, hands, {26: 1})
        for arm, src in hidden["sources"].items():
            copy = hands.copy()
            grants = {int(k): v for k, v in src["grants"].items()}
            check(src["words"], copy, grants)
            assert copy == [
                reports(p["after"][arm], set(range(len(d))), True)[u]
                for u in range(len(d))
            ]
            trits = readings[name]["readings"][arm]["trits"]
            assert all(
                (sum(w[u] * n for u, n in grants.items()) - trits[str(f)]) % 3 == 0
                for f, (w, _) in basis.items()
            )
            for flight in p["after"][arm]:
                check(flight, copy, {26: 1})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    public = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    readings = scan(public)
    audit(
        public,
        json.loads(gzip.decompress((HERE / "sealed.json.gz").read_bytes())),
        readings,
    )
    raw = json.dumps(readings, sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    for name, data in readings.items():
        print(name, data["comparisons"]["AC"]["first"], data["everyPair"])
