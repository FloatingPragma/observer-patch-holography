"""Resolve both baryon candidates against ten fragmentation channels and seven relaxed cuts."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, diags, eye

from ...row_14.neutral_singlet_profile import measure as profile
from ....electric import CHARGE_THIRDS, swap_term, repair_terms
from .spectral import certified_floor, effect_interval, exact_line_ray, require

HERE = Path(__file__).resolve().parent
WORDS = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
CUTS = range(1, 8)
SITES = tuple(range(6))


def alternating(letters):
    if len(set(letters)) != 3:
        return 0
    return (-1) ** sum(a > b for a, b in combinations(letters, 2))


def fragment_vectors(pair_frame):
    triples = [side for side in combinations(SITES, 3) if 0 in side]
    cols = []
    for left in triples:
        right = sorted(set(SITES) - set(left))
        cols.append(
            [alternating([w[i] for i in left]) * alternating([w[i] for i in right]) for w in WORDS]
        )
    frame = np.array(cols, dtype=int).T
    cross = (pair_frame.T @ frame) ** 2
    require(
        np.all(np.diag(frame.T @ frame) == 36) and np.all(np.diag(pair_frame.T @ pair_frame) == 48),
        "Wrong determinant",
    )
    require(np.array_equal(2 * (frame @ frame.T), pair_frame @ pair_frame.T), "Different singlet spans")
    require(
        np.array_equal((frame.T @ frame) @ (frame.T @ frame), 72 * (frame.T @ frame)),
        "Two-triple frame is not tight",
    )
    require(
        np.array_equal(np.unique(cross), [0, 576]) and np.all((cross == 576).sum(axis=1) == 6),
        "Unexpected channel overlap",
    )
    return frame, triples


def bond_swaps(placements, charged, flux):
    ordered = []
    for weak in placements:
        for c in WORDS:
            it = iter(c)
            ordered.append(
                tuple(
                    (4 if charged and j == weak[1] else 5) if j in weak else next(it) for j in range(8)
                )
            )
    idx = {w: i for i, w in enumerate(ordered)}
    indices = np.arange(len(ordered))
    swaps = []
    for cut in CUTS:
        edge = cut - 1
        moved = []
        for i, w in enumerate(ordered):
            f = int(flux[i, edge])
            t = swap_term(w[edge], w[cut], f)
            y = (*w[:edge], t.left, t.right, *w[cut + 1 :])
            j = idx[y]
            require(
                y[edge : cut + 1] == (w[cut], w[edge]) and t.flux == flux[j, edge] and t.amplitude == 1,
                "Non-native dressed exchange",
            )
            moved.append(j)
        swaps.append(
            csr_matrix(
                (np.ones(len(indices), dtype=int), (moved, indices)), shape=(len(indices), len(indices))
            )
        )
    return swaps


def lowest(records):
    return [min(x[0] for x in records), min(x[1] for x in records)] if records else None


def run_line(name, frozen=None):
    charged = name == "charged"
    charge, flux, pairs, matchings, placements, lift, primitive, exchange = profile.make_registers(
        charged
    )
    frags, triples = fragment_vectors(pairs)
    op = 9 * exchange + diags((flux**2).sum(axis=1), dtype=int)
    full = (primitive.T @ op @ primitive).toarray().astype(np.int64)
    gram = (primitive.T @ primitive).toarray().astype(np.int64)
    invariant = (lift.T @ op @ lift).toarray()
    eigen, v = eigh(invariant / 18, subset_by_index=[0, 1])
    cutoff = Fraction(17, 10) if charged else Fraction(2)
    # The published exact inertia test supplies the one-line dimension at this cutoff.
    require(eigen[0] < float(cutoff) < eigen[1], "Changed original spectral cutoff")
    line = np.asarray(lift @ v[:, 0])
    z, norm = exact_line_ray(op, primitive, line, float(eigen[0]), cutoff)
    singlet = z.reshape(-1, 90).astype(object)
    amplitudes = singlet @ pairs.astype(object)
    pair_scores = np.square(amplitudes).sum(axis=0)
    best = int(np.argmax(pair_scores))
    chosen = best if frozen is None else frozen
    adaptive = effect_interval(np.square(np.max(np.abs(amplitudes), axis=1)).sum(), 48 * norm)
    # Control with the original fixed 3/2/3 local charge regions, without discarding any outcomes.
    fixed = next(i for i, m in enumerate(matchings) if tuple(map(tuple, m)) == ((0, 1), (2, 3), (4, 5)))
    local = []
    for i, weak in enumerate(placements):
        counts = [sum(j not in weak for j in region) for region in [range(3), range(3, 5), range(5, 8)]]
        if counts == [2, 2, 2]:
            local.append(i)
    local_joint = effect_interval(sum(int(amplitudes[i, fixed]) ** 2 for i in local), 48 * norm)
    fragment_amp = singlet @ frags.astype(object)
    conditional_separate = effect_interval(
        np.square(np.max(np.abs(fragment_amp), axis=1)).sum(), 36 * norm
    )
    colour = {
        "ordered_pairs_of_colour_ranks": [[list(pair) for pair in group] for group in matchings],
        "fixed_matching_probabilities_millionths": [effect_interval(n, 48 * norm) for n in pair_scores],
        "best_fixed_index": best,
        "transferred_index": chosen,
        "transferred_probability_millionths": effect_interval(pair_scores[chosen], 48 * norm),
        "weak_conditioned_best_millionths": adaptive,
        "fixed_regional_joint_millionths": local_joint,
        "weak_conditioned_best_two_triple_millionths": conditional_separate,
    }
    swaps = bond_swaps(placements, charged, flux)
    ident = eye(op.shape[0], format="csr", dtype=int)
    require(
        (sum((ident - s for s in swaps), 0 * ident) - exchange).nnz == 0, "Bond calibration disagrees"
    )
    records = []
    for cut, s in zip(CUTS, swaps):
        edge = cut - 1
        odd_twice = ident - s
        odd_mom = sum(int(a) * int(b) for a, b in zip(z, odd_twice @ z))
        sq = flux[:, edge] ** 2
        field_mom = sum(int(x) ** 2 * int(f) for x, f in zip(z, sq))
        matched = 1 - Fraction(odd_mom, 2 * norm) + Fraction(field_mom, 18 * norm)
        net = 3 if charged else 0
        # Only the active exterior after the charged source shortens by one net-flux link.
        raw = matched - Fraction(net**2, 18)

        def work_interval(value):
            from math import floor, ceil

            # The two positive scaled effects have spectral ranges <=1 and <=2.
            return [floor(value * 10**6) - 30, ceil(value * 10**6) + 30]

        contact = (primitive.T @ odd_twice @ primitive).toarray().astype(np.int64)
        zero_gap = full - 9 * contact
        field = (primitive.T @ diags(sq, dtype=int) @ primitive).toarray().astype(np.int64)
        blocks = {}
        for i, weak in enumerate(placements):
            lower = sum(j < cut for j in (weak[:1] if charged else weak))
            upper = int(charged and weak[1] < cut)
            blocks.setdefault((lower, upper), []).extend(range(5 * i, 5 * i + 5))
        rows = []
        for (lower, upper), indices in sorted(blocks.items()):
            ix = np.ix_(indices, indices)
            c = cut - lower - upper
            left_flux = c - 3 * lower
            require(np.array_equal(field[ix], left_flux**2 * gram[ix]), "Incorrect gap field")
            rest = sorted(set(range(len(full))) - set(indices))
            require(
                not np.any(zero_gap[np.ix_(indices, rest)]), "Fragment exchanges crossed the opening"
            )
            base = certified_floor(zero_gap[ix], gram[ix])
            # One vacancy shifts every line in this conserved block by F^2/18.
            l = Fraction(left_flux**2, 18) * 10000
            from math import floor, ceil

            row = {
                "left_lower": lower,
                "left_upper": upper,
                "left_colours": c,
                "left_flux_thirds": left_flux,
                "dimension": len(indices),
                "touch_removed_floor_1e4": base,
                "one_extra_link_floor_1e4": [floor(base[0] + l), ceil(base[1] + l)],
            }
            if c == 3:
                # Independent colour singlet on each fragment, permitting arbitrary weak-position amplitudes.
                # In sorted path order the three leftmost colours form one of the ten possible triples.
                col = triples.index((0, 1, 2))
                t = frags[:, col]
                embed_indices = sorted({j // 5 for j in indices})
                from scipy.sparse import kron

                F = kron(eye(len(placements), dtype=int), csr_matrix(t.reshape(-1, 1)), format="csr")[
                    :, embed_indices
                ]
                piece = (F.T @ (op - 9 * odd_twice) @ F).toarray().astype(np.int64)
                metric = (F.T @ F).toarray().astype(np.int64)
                row["two_colour_singlets_floor_1e4"] = certified_floor(piece, metric)
            rows.append(row)
        records.append(
            {
                "cut_after": cut,
                "pinned_gap_matched_work_millionths": work_interval(matched),
                "pinned_gap_fixed_exterior_work_millionths": work_interval(raw),
                "sectors": rows,
                "lowest_one_link_1e4": lowest([row["one_extra_link_floor_1e4"] for row in rows]),
                "lowest_zero_flux_1e4": lowest(
                    [row["touch_removed_floor_1e4"] for row in rows if row["left_flux_thirds"] == 0]
                ),
            }
        )
    zeros = [row for cut in records for row in cut["sectors"] if row["left_flux_thirds"] == 0]
    return {
        "joined_line_energy_1e4": certified_floor(full, gram),
        "colour": colour,
        "lowest_one_link_relaxed_1e4": lowest([cut["lowest_one_link_1e4"] for cut in records]),
        "lowest_zero_flux_relaxed_1e4": lowest([row["touch_removed_floor_1e4"] for row in zeros]),
        "lowest_two_colour_neutral_triples_at_zero_flux_1e4": lowest(
            [row["two_colour_singlets_floor_1e4"] for row in zeros if row["left_colours"] == 3]
        ),
        "cuts": records,
    }


def acquire(archive):
    gates = profile.enrol(archive)
    neutral = run_line("neutral")
    charged = run_line("charged", neutral["colour"]["transferred_index"])
    primitive = 0
    for a in range(7):
        for b in range(7):
            for term in repair_terms(a, b):
                for old, new in [(a, term.left), (b, term.right)]:
                    require(
                        (old if 1 <= old <= 3 else 0) == (new if 1 <= new <= 3 else 0),
                        "Primary moved a colour",
                    )
                if a != 6 and b != 6:
                    require(
                        (term.left, term.right, term.amplitude) == (a, b, 1),
                        "Changed vacancy/single primary",
                    )
                primitive += 1
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": profile.rings.MANIFEST,
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "enrolled_gates": gates,
        "primary_ordered_inputs": 49,
        "primary_output_terms": primitive,
        "classical_two_triple_pair_cap": "1/3",
        "uniform_two_triple_reading": "1/5",
        "six_by_ten_overlap_counts_per_matching": {"0": 4, "1/3": 6},
        "neutral": neutral,
        "charged": charged,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire(args.archive)
    out = HERE / "readings.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(json.loads(out.read_bytes()) == result, "Deposited result differs")
    for name in ("neutral", "charged"):
        row = result[name]
        print(name, {k: v for k, v in row.items() if k not in ("cuts", "colour")})
        print(
            "fixed",
            row["colour"]["transferred_index"],
            row["colour"]["transferred_probability_millionths"],
        )
