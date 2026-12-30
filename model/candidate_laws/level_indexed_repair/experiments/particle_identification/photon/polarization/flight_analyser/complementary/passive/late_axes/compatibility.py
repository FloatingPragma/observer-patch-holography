"""Exact compatibility and dimension checks on catcher credit two, flight 22."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
SOURCES = (1, 2, 4, 8, 14, 13, 11, 7)
SETTINGS = (3, 5, 9)  # AB, AC, AD
ANSWERS = (-1, 0, 1)  # minus, unresolved, plus
ZERO, IDENTITY = (0, 0, 0, 0), (1, 0, 0, 0)


def enrolled(source, pair):
    return 2 * (source & pair).bit_count() > source.bit_count()


def read(data, reference):
    catcher = str(data["science"][-2])
    fine = {}
    for source in SOURCES:
        prefix = None
        for pair in (*SETTINGS, *(15 ^ m for m in SETTINGS)):
            run = data["arms"][f"{source}/{pair}/{reference}/open"]
            launch = run["contacts"][:run["prefix"]]
            if prefix is None:
                prefix = launch
            assert launch == prefix
            incoming = [byte for byte in bytes.fromhex(run["books"][catcher]) if (byte & 7) >= 3]
            assert len(incoming) == 2 and incoming[0] >> 3 == reference
            n = (incoming[1] >> 3).bit_count()
            fine[source, pair] = {2: 1, 3: 0, 4: -1}[n]
    return fine


def probability(fine, prepared, mounting, outcome):
    cohort = [s for s in SOURCES if enrolled(s, prepared)]
    assert len(cohort) == 4
    return Fraction(sum(fine[s, mounting] == outcome for s in cohort), len(cohort))


def effect(fine, mounting, outcome):
    # Coefficients in the ordered basis I, sigma_Z, sigma_X, sigma_Y.
    means, components = [], []
    for axis in SETTINGS:
        left = probability(fine, axis, mounting, outcome)
        right = probability(fine, axis ^ 15, mounting, outcome)
        means.append((left + right) / 2)
        components.append((left - right) / 2)
    assert len(set(means)) == 1
    return (means[0], *components)


def total(effects):
    return tuple(map(sum, zip(*effects, strict=True)))


def check(fine):
    effects = {}
    for i, m in enumerate(SETTINGS):
        for out in ANSWERS:
            value = effect(fine, m, out)
            want = [Fraction(1, 4) if out else Fraction(1, 2), 0, 0, 0]
            want[i + 1] = Fraction(out, 4)
            assert value == tuple(want) == effect(fine, m ^ 15, -out)
            effects[i, out] = value
        assert total([effects[i, out] for out in ANSWERS]) == IDENTITY
    # A two-axis parent POVM has only single-axis conclusive outcomes.
    for i, j in combinations(range(3), 2):
        parent = {}
        for a, b in product(ANSWERS, repeat=2):
            parent[a, b] = effects[i, a] if a and not b else (
                effects[j, b] if b and not a else ZERO)
        for a in ANSWERS:
            assert total([parent[a, b] for b in ANSWERS]) == effects[i, a]
            assert total([parent[b, a] for b in ANSWERS]) == effects[j, a]
    # Nonparallel rank-one margins cannot share a positive joint effect.
    # Summing the mutually disjoint conclusive effects leaves negative
    # weight for the all-unresolved result on a hypothetical three-axis parent.
    conclusive = total([effects[i, sign] for i in range(3) for sign in (-1, 1)])
    assert conclusive == (Fraction(3, 2), 0, 0, 0)
    signatures = {s: tuple(fine[s, m] for m in SETTINGS) for s in SOURCES}
    assert len(set(signatures.values())) == 8
    assert all(any(a != b for a, b in zip(signatures[s], signatures[t], strict=True))
               for s, t in combinations(SOURCES, 2))
    assert sorted(sum(out != 0 for out in row) for row in signatures.values()) == [1]*6 + [3]*2
    # Confirm the same data arise from a diagonal eight-state model.
    for m in (*SETTINGS, *(15 ^ u for u in SETTINGS)):
        cohorts = [{s for s in SOURCES if fine[s, m] == y} for y in ANSWERS]
        assert sum(map(len, cohorts)) == len(set.union(*cohorts)) == 8
    return signatures


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"1", "202"}
    first = None
    for level, mounting in data.items():
        for reference in (3, 12):
            signatures = check(read(mounting, reference))
            if first is None:
                first = signatures
            assert signatures == first
        print(f"Level {level}: both references give pairwise compatibility, a three-axis "
              "conclusive sum of 3I/2 and eight distinct fine response triples.")
    signs = {-1: "-", 0: "?", 1: "+"}
    for source, row in first.items():
        label = "".join(s for i, s in enumerate("ABCD") if source & (1 << i))
        print(f"{label:>3}  {''.join(signs[a] for a in row)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
