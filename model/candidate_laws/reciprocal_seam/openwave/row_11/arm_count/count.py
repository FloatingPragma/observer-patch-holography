"""Exact count of stationary weak directions on two calibrated arms."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
WORDS = list(combinations(range(9), 4))
LOWER = sp.SparseMatrix(
    84,
    126,
    {
        (i, j): 1
        for i, t in enumerate(combinations(range(9), 3))
        for j, w in enumerate(WORDS)
        if set(t) <= set(w)
    },
)
ARMS = [(0, 1, 2, 3, 4), (5, 6, 7, 8, 4)]
NAMES = ["00", "10", "01"]
ID = sp.SparseMatrix.eye(126)


def two_arms():
    a = {(0, 2): 1, (0, 3): -1, (1, 2): -1, (1, 3): 1}
    b = {(0, 1): 1, (2, 3): -1, (0, 4): -1, (1, 4): -1, (2, 4): 1, (3, 4): 1}

    def combine(left, right):
        values = {}
        for x, y in product(left, right):
            z = tuple(sorted((*x, *(ARMS[1][j] for j in y))))
            assert len(set(z)) == 4
            values[z] = left[x] * right[y]
        return sp.Matrix([values.get(w, 0) for w in WORDS])

    v = sp.Matrix.hstack(combine(a, a), combine(b, a), combine(a, b))
    assert v.T * v == sp.diag(16, 24, 24) and LOWER * v == sp.zeros(84, 3)
    assert all(sum(bool(q) for q in row) <= 1 for row in v.tolist())
    return v


def coefficients(w):
    totals = []
    for arm in ARMS:
        i, j, k, m = (int(a not in w) for a in arm[:4])
        y = i + j + k + m
        totals.append((i * j + k * m, (y - 2) * (y - 3) // 2))
    return (*[x for x, y in totals], *[y for x, y in totals])


C = [coefficients(w) for w in WORDS]


def nullity(idx):
    # Integer columns. A nonzero minor modulo 101 gives a lower bound on rank.
    # The explicit rational vectors give the opposite inequality.
    M = LOWER[:, idx]
    pivots = {}
    for col in M.T.tolist():
        x = list(map(int, col))
        for i in range(len(x)):
            q = x[i]
            if q:
                if i not in pivots:
                    inv = pow(q, -1, 101)
                    pivots[i] = [z * inv % 101 for z in x]
                    break
                x = [(a - q * b) % 101 for a, b in zip(x, pivots[i])]
    # Independent exact elimination in the rational field.
    assert sp.polys.matrices.DomainMatrix.from_Matrix(M).to_field().rank() == len(
        pivots
    )
    return len(idx) - len(pivots)


def classify(v):
    # A word's coefficient tuple multiplies (d_L,d_R,stem_L,stem_R).
    keys = sorted(set(C))
    tags = [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0)]
    for i, k in enumerate(tags):
        assert {C[j] for j in range(126) if v[j, i]} == {k}
    assert len(keys) == 10

    def compatible(a, b):
        delta = tuple(x - y for x, y in zip(a, b))
        return min(delta) < 0 < max(delta) and not (
            delta[0] % 2 == delta[2] % 2
            and delta[1] % 2 == delta[3] % 2
            and (delta[0] + delta[1]) % 2
        )

    sets = [
        frozenset(s)
        for size in range(1, len(keys) + 1)
        for s in combinations(keys, size)
        if all(compatible(a, b) for a, b in combinations(s, 2))
    ]
    maximal = [s for s in sets if not any(s < t for t in sets)]
    rows = []
    for s in maximal:
        idx = [i for i, key in enumerate(C) if key in s]
        surviving = [NAMES[i] for i, key in enumerate(tags) if key in s]
        assert nullity(idx) == len(surviving)
        rows.append(
            dict(
                coefficients=sorted(s),
                words=len(idx),
                rank_mod_101=len(idx) - len(surviving),
                weak_labels=surviving,
            )
        )
    # Exact countercheck outside integer balance, at d_L = stem_L = 1.
    idx = [
        i for i, c in enumerate(C) if sum(x * y for x, y in zip(c, (1, 3, 1, 2))) == 4
    ]
    witness = LOWER[:, idx].nullspace()
    assert len(witness) == nullity(idx) == 1
    return dict(
        classes=keys,
        maximal_sets=rows,
        resonance_extra_direction=dict(
            weights=[1, 3, 1, 2],
            twice_gap=4,
            word_count=len(idx),
            nonzero={
                "".join(map(str, WORDS[i])): str(q)
                for i, q in zip(idx, witness[0])
                if q
            },
        ),
    )


def sectors(prices):
    groups = defaultdict(list)
    for i, q in enumerate(prices):
        groups[q].append(i)
    return {str(q): nullity(idx) for q, idx in sorted(groups.items())}


def read_tags(swaps, v, prices):
    # Each double transposition below is compared with idle as a whole.
    assert sum(swaps.values(), sp.SparseMatrix.zeros(126)) - 12 * ID == LOWER.T * LOWER

    def mean_odd(z):
        return sum(1 - z.dot(s * z) / z.dot(z) for s in swaps.values()) / 72

    assert all(mean_odd(v[:, j]) == sp.Rational(1, 3) for j in range(3))
    control = mean_odd(ID[:, 0])
    assert control == sp.Rational(5, 18)
    flags = []
    p = []
    for arm in ARMS:

        def swap(i, j):
            return swaps[tuple(sorted((arm[i], arm[j])))]

        w = swap(0, 1) * swap(2, 3)
        r = swap(0, 2) * swap(1, 3)
        assert w * r == r * w
        p.append((w, r))
        flags.append((ID + w) * (ID - r) / 4)
    E = sp.SparseMatrix.diag(*prices)
    assert all(g * E == E * g for w, r in p for g in (w, r))
    # The rank of lowering is 84. Its kernel projector is determined by overlap.
    D = sp.Matrix(
        126,
        126,
        lambda i, j: sp.Rational(
            (-1) ** (4 - len(set(WORDS[i]) & set(WORDS[j]))),
            3 * sp.binomial(5, 4 - len(set(WORDS[i]) & set(WORDS[j]))),
        ),
    )
    assert (
        LOWER * D == sp.zeros(84, 126)
        and D.T == D
        and D.trace() == 42
        and D * D == D
        and nullity(list(range(126))) == 42
    )
    tags = {}
    for bits in [*NAMES, "11"]:
        g = sp.prod(f if b == "1" else ID - f for b, f in zip(bits, flags))
        assert g * g == g and g.T == g and D * g == g * D
        dim = int((D * g).trace())
        floor = min(prices[i] for i in range(126) if g[i, i])
        record = dict(weak_directions=dim, minimum_before_weak_constraint=str(floor))
        if bits != "11":
            u = v[:, NAMES.index(bits)]
            assert g * u == u and E * u == floor * u
            # An exchange on the other arm preserves both bits and can change the work.
            z = swaps[(1, 2) if bits == "01" else (6, 7)] * u
            change = z.dot(E * z) / z.dot(z) - floor
            assert g * z == z and LOWER * z == sp.zeros(84, 1) and change > 0
            record["higher_mean_at_same_bits"] = str(change)
        else:
            # The two weak directions here can minimize a mean without sharp work.
            basis = sp.Matrix.hstack(*(D * g).columnspace())
            assert basis.cols == 2
            mean = (basis.T * basis).inv() * basis.T * (36 * E) * basis
            assert mean.charpoly().all_coeffs() == [1, -242, 121**2 - 72]
            record["mean_extrema"] = ["(121 - 6 sqrt(2))/36", "(121 + 6 sqrt(2))/36"]
        tags[bits] = record
    stages = []
    for j, arm in enumerate(ARMS):

        def pair(i, k):
            return swaps[tuple(sorted((arm[i], arm[k])))]

        fresh = pair(1, 2) * pair(3, 4) * v[:, 0]
        w, r = p[j]
        first = (ID + w) * fresh / 2
        selected = (ID - r) * first / 2
        assert selected == v[:, j + 1] / 2
        assert tags[NAMES[j + 1]]["weak_directions"] > 1
        # Symmetric singlet on four sites. Both individual pairs have even parity.
        c = (ID + pair(0, 1)) * pair(1, 2) * v[:, 0]
        assert pair(2, 3) * c == c and r * c == c and LOWER * c == sp.zeros(84, 1)
        assert pair(0, 1) * selected == selected and pair(2, 3) * selected == selected
        assert r * selected == -selected
        alt = c.dot(E * c) / c.dot(c)
        curr = selected.dot(E * selected) / selected.dot(selected)
        assert alt < curr

        def mean(z):
            return z.dot(E * z) / z.dot(z)

        d = (1, 3)[j]
        lower = pair(1, 2) * selected
        assert LOWER * lower == sp.zeros(84, 1) and (flags[j] * lower).is_zero_matrix
        assert mean(lower) == curr - sp.Rational(d, 6)
        returned = pair(3, 4) * lower
        direct = returned.dot(v[:, 0]) ** 2 / (16 * returned.dot(returned))
        assert direct == sp.Rational(3, 8) and mean(returned) == curr - sp.Rational(
            d, 4
        )
        stages.append(
            dict(
                arm=j,
                work_after_one_exchange=str(mean(lower)),
                work_after_two_exchanges=str(mean(returned)),
                return_to_first_line=str(direct),
                first_rejected=str(1 - first.dot(first) / 16),
                second_rejected=str((first.dot(first) - selected.dot(selected)) / 16),
                selected=str(selected.dot(selected) / 16),
                selected_work=str(curr),
                lower_mean_without_fork_interchange_sign=str(alt),
            )
        )
    return dict(
        labels=tags,
        probes=stages,
        mean_odd=dict(pure="1/3", resolved_order=str(control)),
    )


def run():
    from .records import observe

    v = two_arms()
    fixture = (HERE / "fixture.json").read_bytes()
    raw, swaps = observe(json.loads(fixture), WORDS, v[:, 0])
    sums = raw["squares"]
    assert sums == [49 + 18 * sum(a * b for a, b in zip(c, (1, 3, 2, 2))) for c in C]
    live = sectors(sums)
    assert {int(q): u for q, u in live.items() if u} == {49: 1, 67: 1, 103: 1}
    ctrl = raw["shifted_squares"]
    shifted = sectors(ctrl)
    assert sum(shifted.values()) == 1
    assert len({q for q, k in zip(ctrl, v[:, 0]) if k}) == 1
    prices = [sp.Rational(q, 36) for q in sums]
    return dict(
        fixture_sha256=sha256(fixture).hexdigest(),
        count=classify(v),
        measurements=raw,
        by_squared_flux=live,
        changed_reference=shifted,
        **read_tags(swaps, v, prices),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O for exact assertions")
    data = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        if data != (HERE / "readings.json").read_text():
            raise ValueError("Arm count receipt differs")
        print("Arm comparison verified")
    else:
        print(data, end="")
