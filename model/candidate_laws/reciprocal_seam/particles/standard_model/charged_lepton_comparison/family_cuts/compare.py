"""How small a receiver identifies a line independently of its two internal directions?"""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..independent_energy.relay import (
    PAIRS,
    TRIPLES,
    IDENTITY,
    kernel,
    native,
    seven_basis,
)
from ..independent_energy.relay_spectra import orbit

HERE = Path(__file__).resolve().parent
SUBSETS = [s for k in range(1, 8) for s in combinations(range(7), k)]
SPLITS = {
    s: np.array([tuple(int(a in w) for a in s) for w in TRIPLES])
    @ (2 ** np.arange(len(s)))
    for s in SUBSETS
}
SUPPORT = {s: tuple(i for i in range(7) if i not in s) for s in SUBSETS}
SPLITS[()] = np.zeros(35, dtype=int)
BONDS = list(combinations(range(3), 2))


def integers(m):
    scale = sp.ilcm(*(sp.denom(x) for x in m))
    a = np.array((scale * m).tolist(), dtype=np.int64)
    assert sp.Matrix(a) == scale * m and abs(a).max() < 1000
    return a


def reduced(block, s):
    # For any accepted input the possible kept vectors span the column space.
    # Include both independent source directions, even for matched phases.
    u = SPLITS[s]
    v = SPLITS[SUPPORT[s]]
    data = np.zeros((max(u) + 1, max(v) + 1, 2), dtype=np.int64)
    data[u, v, :] = block
    z = data.reshape(len(data), -1)
    return z[:, np.any(z, axis=0)]


def label(s):
    return "".join(map(str, s))


def minimal(subsets):
    result = []
    for s in subsets:
        if not any(set(q) <= set(s) for q in result):
            result.append(s)
    return [label(x) for x in result]


def parity_readers(blocks, operators):
    # Use simultaneous disjoint pair flags, keeping all possible tuples.
    for length in (2, 3):
        hits = []
        for pairs in combinations(PAIRS, length):
            if len(set(sum(pairs, ()))) != 2 * length:
                continue
            records = [set() for _ in blocks]
            for signs in product((0, 1), repeat=length):
                for i, x in enumerate(blocks):
                    for pair, flag in zip(pairs, signs):
                        x = x + (1 - 2 * flag) * x[operators[pair]]
                    if np.any(x):
                        records[i].add(label(signs))
            if all(not records[i] & records[j] for i, j in BONDS):
                hits.append(
                    dict(
                        pairs=[label(e) for e in pairs],
                        readings=[sorted(y) for y in records],
                    )
                )
        if hits:
            return hits
    return []


def sums(blocks, odd):
    # The tested four-site reader is the sum of all six odd effects on that cut.
    sharp = {}
    for n in (2, 4):
        for sites in combinations(range(7), n):
            local = sum((odd[e] for e in combinations(sites, 2)), sp.zeros(35))
            labels = []
            for b in blocks:
                v = sp.Matrix(b)
                h = local * v
                q = sp.trace(v.T * h) / sp.trace(v.T * v)
                if h != q * v:
                    break
                labels.append(q)
            if len(set(labels)) >= 2 and len(labels) == 3:
                sharp[sites] = tuple(map(str, labels))
    return [
        {label(x): sharp[x], label(y): sharp[y]}
        for x, y in combinations(sharp, 2)
        if len(x) == 2
        and set(x).isdisjoint(y)
        and len(set(zip(sharp[x], sharp[y]))) == 3
    ]


def concentration():
    # Six mutually orthogonal sharp directions. For a rank-six test ensemble the
    # best possible sum of successes is the sum of the top six eigenvalues.
    L = sp.Matrix([[int(set(p) <= set(w)) for w in TRIPLES] for p in PAIRS])
    W = kernel(L)
    assert W.cols == 14
    gram = (W.T * W).inv()
    results = []
    for k in range(1, 7):
        extrema = []
        for j in range(4):
            select = sp.diag(*(int(len(set(t) & set(range(k))) == j) for t in TRIPLES))
            compressed = gram * W.T * select * W
            eig = compressed.eigenvals()
            values = sorted(
                [value for value, count in eig.items() for _ in range(count)]
            )
            assert len(values) == 14 and all(0 <= q <= 1 for q in values)
            extrema.append((sum(values[-6:]) / 6, j, values.count(1), values))
        p, j, d, values = max(extrema)
        assert p <= sp.Rational(8, 9)
        results.append(
            dict(
                kept=k,
                best_upper_count=j,
                perfect_dimension=d,
                best_possible_success=str(p),
                eigenvalues=list(map(str, values)),
            )
        )
    return results


def transfer(x, z, swap, flag):
    """Return the phase on a neutral flag which makes a two-pulse split recombine in z."""
    phase = (-1 - 2 * sp.I * sp.sqrt(2)) / 3
    pulse = IDENTITY + (phase - 1) * swap
    split = pulse * x
    assert (split.T.conjugate() * flag * split).applyfunc(sp.expand) == x.T * x / 2
    a = pulse * (split - flag * split)
    b = pulse * flag * split
    shift = sp.expand_complex(sp.simplify(-(x.T * a)[0, 0] / (x.T * b)[0, 0]))
    assert sp.simplify(shift * sp.conjugate(shift)) == 1
    final = (a + shift * b).applyfunc(sp.expand)
    assert (z * (z.T * z).inv() * z.T * final - final).applyfunc(
        sp.simplify
    ) == sp.zeros(35, 2), (shift, final[:6, :])
    assert (final.T.conjugate() * final).applyfunc(sp.simplify) == x.T * x
    return str(shift)


def examine(orbit_row, steady, odd):
    active = tuple(tuple(x) for x in orbit_row["pairs"])
    H = sum((odd[e] for e in active), sp.zeros(35))
    lines = [sp.Rational(x) for x in orbit_row["lines"]]
    blocks = []
    for x in lines:
        source = steady * kernel((H - x * IDENTITY) * steady)
        assert source.rank() == 2
        blocks.append(integers(source))
    # Test all weak subsets after calibrated decoding of the tree flux.
    # No reading of the lost tips, the radiative field or controller is used.
    complete = []
    separated = {b: [] for b in BONDS}
    sharp = []
    for s in SUBSETS:
        matrices = [reduced(b, s) for b in blocks]
        good = []
        for i, j in BONDS:
            if not np.any(matrices[i].T @ matrices[j]):
                separated[i, j].append(s)
                good.append((i, j))
        if len(good) == 3:
            complete.append(s)
            if (
                len(
                    {
                        r.bit_count()
                        for b in blocks
                        for r in SPLITS[s][np.any(b, axis=1)]
                    }
                )
                == 1
            ):
                sharp.append(s)
    operators = {
        e: np.asarray((IDENTITY - 2 * t).tolist(), dtype=int).argmax(axis=1)
        for e, t in odd.items()
    }
    readings = parity_readers(blocks, operators)
    witnesses = sums(blocks, odd)
    assert minimal(sharp) == ["0123456"]
    assert len(witnesses) == 1
    left, right = witnesses[0]
    assert len(left) == 2 and len(right) in [2, 4]
    assert minimal(complete) == ["".join(sorted(left + right))]
    assert bool(readings) == (len(right) == 2)
    # A controlled comparison of two disjoint swaps or of six pair terms is
    # sufficient. Reconstruct the level operator on all six directions.
    matrix = sp.Matrix(
        [[1, sp.Rational(x), sp.Rational(y)] for x, y in zip(*witnesses[0].values())]
    )
    coeff = matrix.inv() * sp.Matrix(lines)
    reconstructed = coeff[0] * IDENTITY
    for c, subset in zip(coeff[1:], [left, right]):
        reconstructed += c * sum(
            (odd[e] for e in combinations(map(int, subset), 2)), sp.zeros(35)
        )
    for b in blocks:
        assert (H - reconstructed) * sp.Matrix(b) == sp.zeros(35, 2)
    response = []
    for arm in [(1, 2, 3), (4, 5, 6)]:
        paid = sp.diag(*(int(len(set(w) & set(arm)) == 1) for w in TRIPLES))
        measures = []
        for b in blocks:
            u = sp.Matrix(b)
            rates = ((u.T * u).inv() * u.T * paid * u).eigenvals()
            measures.append(sorted(map(str, rates)))
        response.append(measures)
    matched = []
    for arm in TRIPLES:
        charges = np.array([3 - len(set(arm) & set(w)) for w in TRIPLES])
        for i, j in BONDS:
            if any(np.any(blocks[y][charges != 2]) for y in (i, j)):
                continue
            reduced_pair = [reduced(blocks[y], arm) for y in (i, j)]
            # Equal two-dimensional charge supports, no entanglement with
            # the complement for either line or any orientation.
            if sp.Matrix(np.concatenate(reduced_pair, axis=1)).rank() != 2:
                continue
            rest = [reduced(blocks[y], SUPPORT[arm]) for y in (i, j)]
            if not all(sp.Matrix(x).rank() == 1 for x in rest):
                continue
            assert not np.any(rest[0].T @ rest[1])
            exchange = []
            for e in combinations(SUPPORT[arm], 2):
                move = IDENTITY - 2 * odd[e]
                x, z = map(lambda t: sp.Matrix(blocks[t]), (i, j))
                change = x.T * move * z * (z.T * z).inv() * z.T * move * x
                p = change[0, 0] / (x.T * x)[0, 0]
                assert change == p * x.T * x
                if p:
                    exchange.append([label(e), str(p)])
            assert (i, j) == (0, 2) and len(exchange) == 4
            split = tuple(map(int, exchange[0][0]))
            axis = next(
                s for s in witnesses[0] if set(map(int, s)) <= set(SUPPORT[arm])
            )
            shift = transfer(x, z, odd[split], odd[tuple(map(int, axis))])
            matched.append(
                dict(
                    core=label(arm),
                    pair=[i, j],
                    remainder=label(SUPPORT[arm]),
                    controls=exchange,
                    pulses=[label(split), axis, label(split)],
                    odd_phases=["(-1-2*sqrt(2)*I)/3", shift, "(-1-2*sqrt(2)*I)/3"],
                )
            )
    return dict(
        **orbit_row,
        smallest_receivers=minimal(complete),
        charge_probability_spectra_123_456=response,
        disjoint_odd_sums=witnesses,
        exchange_reconstruction=list(map(str, coeff)),
        minimal_disjoint_comparisons=readings,
        smallest_sharp_weak_receivers=minimal(sharp),
        pairwise={label(k): minimal(v) for k, v in separated.items()},
        matched_charged_cores=matched,
    )


def measure(collider):
    case = json.loads(
        (HERE.parent / "independent_energy/seven_relay.json").read_bytes()
    )
    raw = native(collider, case["layout"])
    _, _, steady, odd, _ = seven_basis(raw)
    families = []
    used = set()
    profiles = Counter()
    for row in case["all_binary_gains"]["three_double_orbits"]:
        family = orbit(tuple(tuple(e) for e in row["pairs"]))
        assert len(family) == row["count"] and not used & family
        used.update(family)
        result = examine(row, steady, odd)
        families.append(result)
        profiles[
            min(map(len, result["smallest_receivers"])),
            len(result["matched_charged_cores"]),
        ] += len(family)
    assert len(used) == 108
    assert profiles == {(4, 0): 36, (4, 1): 24, (6, 0): 48}
    assert all(len(r["smallest_receivers"]) == 1 for r in families)
    return dict(
        manifests=case["layout"]["manifests"],
        camera_sha256=case["layout"]["camera_sha256"],
        sites=case["layout"]["sites"],
        wasm=raw["wasm_sha256"],
        settings=len(used),
        subsets_per_setting=len(SUBSETS),
        best_charge_by_size=concentration(),
        profiles=[
            dict(minimum_tips=k, matched_pairs=p, count=n)
            for (k, p), n in sorted(profiles.items())
        ],
        representatives=families,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(measure(args.collider), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print("Verified all three-line settings and receivers.")
    else:
        print(output, end="")
