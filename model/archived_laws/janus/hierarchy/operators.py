"""Finite GF(2) operator counts. This is algebra, not a Janus run."""

import json
from itertools import permutations, product
from math import prod
from pathlib import Path


def span(xs):
    out = {0}
    for x in xs:
        out |= {a ^ x for a in out}
    return frozenset(out)


def subsets(xs):
    return [
        span([x for j, x in enumerate(xs) if m >> j & 1])
        for m in range(1, 1 << len(xs))
    ]


def outputs(cols):
    out = [0]
    for col in cols:
        out += [a ^ col for a in out]
    return out


def matrices(n, targets):
    # Low bit first within every vector. Low two bits of a 4-vector are the first row.
    found = {s: [] for s in targets}
    for cols in product(range(1, 1 << n), repeat=n):
        values = outputs(cols)
        if len(set(values)) != 1 << n:
            continue
        fixed = frozenset(x for x, y in enumerate(values) if x == y)
        if fixed not in found:
            continue
        rows = tuple(
            sum(((c >> i) & 1) << j for j, c in enumerate(cols)) for i in range(n)
        )
        m = sum(r << (n * i) for i, r in enumerate(rows))
        # Classify constrained lifts with two successive paired inputs.
        causal = n == 4 and not ((cols[2] | cols[3]) & 3)
        one_bit = causal and len(span([cols[0] >> 2, cols[1] >> 2])) <= 2
        verdict = one_bit and cols[0] >> 2 == cols[1] >> 2
        found[fixed].append((m, causal, one_bit, verdict))
    return [found[s] for s in targets]


def choose(families):
    out = []
    order = sorted(range(len(families)), key=lambda i: len(families[i]))
    for i in order:
        used = span(out)
        out.append(next(m for m in families[i] if m not in used))
    assert len(span(out)) == 1 << len(out)
    return [out[order.index(j)] for j in range(len(order))]


def recoding_check(basis):
    """Permute the four matrix entries, then test a recoding that mixes entries."""

    def recode(p):
        return tuple(sum(((x >> j) & 1) << i for i, j in enumerate(p)) for x in basis)

    triples = [recode(p) for p in permutations(range(4))]
    mixed = (1, 3, 4)
    spaces = list(set().union(*(subsets(t) for t in [*triples, mixed])))
    catalog = dict(zip(spaces, matrices(4, spaces), strict=True))

    def families(t):
        return [[row[0] for row in catalog[space] if row[3]] for space in subsets(t)]

    impossible = deficient = 0
    for t in triples:
        choices = families(t)
        if not all(choices):
            impossible += 1
            continue
        selected = [m for j in (1, 2, 3, 5, 6, 7) for m in choices[j - 1]]
        assert len(span(selected)) == 32
        deficient += 1
    assert (impossible, deficient) == (20, 4)
    witness = [51235, 51218, 19489, 35890, 35875, 36626, 35873]
    assert all(m in group for m, group in zip(witness, families(mixed), strict=True))
    assert len(span(witness)) == 128
    return dict(
        permutations_missing_target=impossible,
        permutations_six_targets_rank_five=deficient,
        mixed_basis=mixed,
        mixed_verdict_witness=witness,
    )


def enumerate_lifts():
    first = matrices(2, subsets([1, 2]))
    assert [len(f) for f in first] == [1, 1, 1]
    basis = [f[0][0] for f in first]
    assert basis == [11, 13, 9] and len(span(basis)) == 8
    second = matrices(4, subsets(basis))
    counts = [len(f) for f in second]
    assert counts == [776, 776, 74, 776, 74, 74, 7]
    result = dict(
        first_row_major_lsb=basis,
        unrestricted=counts,
        independent_family_lower_bound=prod(
            m - ((1 << i) - i - 1) for i, m in enumerate(sorted(counts))
        ),
    )
    for i, label in enumerate(("unrestricted", "chronological", "one_bit", "verdict")):
        families = [[m for m, *flags in f if i == 0 or flags[i - 1]] for f in second]
        result[label] = list(map(len, families))
        if min(map(len, families)):
            result[label + "_witness"] = choose(families)
    assert result["one_bit"][2] == 0 and result["verdict"][0] == 0
    result["recoding"] = recoding_check(basis)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    path = (
        Path(__file__).resolve().parents[1] / "records" / "hierarchy" / "operators.json"
    )
    path.write_text(json.dumps(enumerate_lifts(), indent=2) + "\n")
