"""Release the five-level code's charged singlet-colour doublet and its single-stock complement."""

import argparse
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import factorial, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ..colour_binding import chamber, sign
from .quark_channels import ANGLE, fixtures, sheet

HERE = Path(__file__).resolve().parent
OUT = HERE / "conjugate-release.json"
SOURCE = 1431127786
TIMES = (1, 512, 4096)
SHOTS = 2**38
CHARGE_ATTEMPTS = 2**44
SEED = 2026120304


def number(x):
    return float(f"{x:.11g}")


def source_chart():
    identity, fixture = next(
        (i, f) for i, f in fixtures() if i["birth"]["source_offset"] == SOURCE
    )
    graph, _ = chamber(fixture)
    held = json.loads((HERE / "quark-channels.json").read_bytes())
    panel = next(f for f in held["fixtures"] if f["birth"] == identity["birth"])
    ports = panel["available_interior_ports"]
    assert ports == [1, 3, 4, 5, 6]
    assert (fixture["source_gateway"], fixture["partner_gateway"]) == (0, 3)
    # The original positive filling has colours at 1,3,4 and upper at 5.
    # One paid exchange moves the colour at 1 to mouth 0. Independently take
    # the lower from its original port 6 to the same mouth on vacant sites.
    positive_route, negative_route = [1, 0], [6, 3, 4, 5, 0]
    # Edges are local indices in the registered pair-of-cells chamber.
    minimal = [3, 4, 5, 0, 12 + 3, 12 + 2, 12 + 4, 12 + 5]
    guarded = [6, *minimal, 12 + 0]
    for path in (positive_route, negative_route, guarded):
        assert all(b in graph[a] for a, b in zip(path, path[1:]))
    address = lambda i: [
        identity["birth"]["source_offset" if i < 12 else "partner_offset"],
        i % 12,
    ]
    return (
        identity["birth"],
        minimal,
        guarded,
        {
            "positive_colour_route": list(map(address, positive_route)),
            "negative_lower_route": list(map(address, negative_route)),
            "minimal": list(map(address, minimal)),
            "guarded": list(map(address, guarded)),
        },
    )


def sectors(length, colours):
    # Each basis state is an antisymmetric colour determinant and one weak
    # stock, or a single weak stock if colours == 0. There is no Fock sign on
    # an exchange involving the weak stock. All bonds are actual whole-slot swaps.
    return [
        (cs, w)
        for cs in combinations(range(length), colours)
        for w in range(length)
        if w not in cs
    ]


def bond(basis, index, left):
    right = left + 1

    def swapped(i):
        if i == left:
            return right
        if i == right:
            return left
        return i

    destinations, phases, contrast = [], [], []
    for cs, w in basis:
        moved = tuple(swapped(c) for c in cs)
        destinations.append(index[tuple(sorted(moved)), swapped(w)])
        phases.append(sign(moved))
        occ = (*cs, w)
        contrast.append(int((left in occ) != (right in occ)))
    return np.array(destinations), np.array(phases), np.array(contrast)


def native_operator(basis, links):
    index = {s: i for i, s in enumerate(basis)}
    columns = np.arange(len(basis))
    pieces = [bond(basis, index, left) for left in links]
    diagonal = sum(16 * contrast + 1 for _, _, contrast in pieces)
    rows = np.concatenate([columns, *(dest for dest, _, _ in pieces)])
    cols = np.tile(columns, len(pieces) + 1)
    vals = np.concatenate([diagonal, *(-phase for _, phase, _ in pieces)])
    twice = coo_matrix((vals, (rows, cols)), shape=(len(basis), len(basis))).tocsr()
    twice.eliminate_zeros()
    assert (twice != twice.T).nnz == 0
    return index, pieces, twice


def audit_labels(basis, pieces):
    # Independent check on the expanded tensor-product preparations, one
    # signed column per colour word. Every generator must intertwine the two charts.
    for (dest, phases, _), left in zip(pieces, range(len(pieces)), strict=True):
        for k, (cs, w) in enumerate(basis):
            target, tw = basis[dest[k]]
            for order in permutations(cs):
                word = [
                    order.index(a) if a in order else 3 if a == w else -1
                    for a in range(len(pieces) + 1)
                ]
                word[left], word[left + 1] = word[left + 1], word[left]
                after = tuple(word.index(c) for c in range(len(cs)))
                assert tuple(sorted(after)) == target and word[tw] == 3
                assert sign(order) == phases[k] * sign(after)


def taylor_witness(twice, initial, target):
    # Nearest-neighbour moves give a minimum of sixteen hops. Signed entries
    # at shortest order are reconstructed as Python integers, avoiding overflow.
    v = {initial: 1}
    for n in range(17):
        if n < 16:
            assert all(v.get(r, 0) == 0 for r in target)
        else:
            return [v.get(r, 0) for r in target]
        nxt = {}
        for r, coefficient in v.items():
            for at in range(twice.indptr[r], twice.indptr[r + 1]):
                j = int(twice.indices[at])
                nxt[j] = nxt.get(j, 0) + coefficient * int(twice.data[at])
        v = nxt


def energy_counts(state, pieces, rng, attempts, herald_probability=1.0):
    rows, cohorts = [], []
    for dest, phase, contrast in pieces:
        cohort = (
            [attempts, attempts]
            if herald_probability == 1
            else rng.binomial(attempts, herald_probability, size=2).tolist()
        )
        assert min(cohort) > 0
        pcontrast = float(abs(state) ** 2 @ contrast)
        swap = np.vdot(state, phase * state[dest]).real
        podd = np.clip((1 - swap) / 2, 0, 1)
        cohorts.append(cohort)
        rows.append(
            [
                int(rng.binomial(cohort[0], np.clip(pcontrast, 0, 1))),
                int(rng.binomial(cohort[1], podd)),
            ]
        )
    mean = sum(
        8 * c / n + odd / m for (c, odd), (n, m) in zip(rows, cohorts, strict=True)
    )
    # Once the occupations have been heralded, all contrast outcomes are
    # deterministic on the registered sources and exact terminal targets.
    assert all(c in (0, n) for (c, _), (n, _) in zip(rows, cohorts, strict=True))
    # Hoeffding and a union bound for eight signed energy banks.
    radius = sqrt(log(1600) * sum(1 / m for _, m in cohorts) / 2)
    return {
        "attempts_per_bond_per_meter": attempts,
        "accepted_contrast_and_odd_by_bond": cohorts,
        "contrast_and_odd_counts": rows,
        "energy_estimate": number(mean),
        "joint_99_radius": number(radius),
    }


def loading_meter(route, path, colours, weak):
    # Inspect the same soon-to-be-opened guide Hamiltonian on fresh copies,
    # including blank sites outside the moving source, between paid swaps.
    energies = []
    cs, w = set(colours), weak
    for step, port in enumerate(route):
        if step:
            last = route[step - 1]
            assert port not in cs and port != w
            if last == w:
                w = port
            else:
                cs.remove(last)
                cs.add(port)
        mean = 0
        for a, b in zip(path, path[1:]):
            occ = cs | {w}
            if (a in occ) != (b in occ):
                mean += 8.5
            elif a in cs and b in cs:
                mean += 1
            elif a in occ:
                mean += 0.5
        energies.append(mean)
    return energies


def charge_meter(labels, probability, apparatus, rng):
    # The joint remote occupation is heralded first. Without reading a colour
    # label, choose one of the received occupied addresses uniformly. Its
    # inclusive one-stock density is the equally weighted list of these labels.
    gates, weights, _, _ = apparatus
    fringe = np.diagonal(gates, axis1=1, axis2=2)[:, labels].mean(axis=1).imag
    accepted = rng.binomial(CHARGE_ATTEMPTS, probability, size=len(weights))
    assert min(accepted) > 1000
    bright = rng.binomial(accepted, (1 + fringe) / 2)
    n = len(labels)
    gain = n / sin(ANGLE)
    observed = gain * weights @ (2 * bright / accepted - 1)
    # Joint 99% for both signed charge banks conditional on accepted sample sizes.
    radius = gain * sqrt(2 * log(400) * sum(weights**2 / accepted))
    return {
        "attempts_per_word": CHARGE_ATTEMPTS,
        "accepted_by_word": accepted.tolist(),
        "bright_by_word": bright.tolist(),
        "Q_over_e": number(observed),
        "joint_99_radius": number(radius),
    }


def flight(path, positive, rng, apparatus):
    length = len(path)
    cut = length // 2
    lo = cut - 4
    basis = sectors(length, 3 if positive else 0)
    index, pieces, twice = native_operator(basis, range(length - 1))
    audit_labels(basis, pieces)
    emission = ((lo, lo + 1, lo + 3), lo + 2) if positive else ((), cut - 1)
    source = index[emission]
    start = np.eye(1, len(basis), source).ravel()
    h = twice * 0.5
    evals, vv = eigh(h.toarray())
    residual = np.linalg.norm(h @ vv - vv * evals)
    orthogonality = np.linalg.norm(vv @ vv.T - np.eye(len(basis)))
    assert residual < 2e-10 and orthogonality < 5e-10
    occup = [set((*cs, w)) for cs, w in basis]
    target = (
        np.array([s == set(range(cut, cut + 4)) for s in occup])
        if positive
        else np.array([cut in s for s in occup])
    )
    received = np.array([all(a >= cut for a in s) for s in occup])
    categories = [
        2 * sum(a >= cut for a in s) + int(max(s) - min(s) + 1 == len(s)) for s in occup
    ]
    # No flux across the cut during the held control, even when all other bonds
    # stay live. Verify the exact invariant subspace and protect all stock counts.
    _, _, held = native_operator(basis, [i for i in range(length - 1) if i != cut - 1])
    left_only = np.array([max(s) < cut for s in occup])
    assert held[~left_only, :][:, left_only].nnz == 0
    energies = loading_meter(
        [1, 0] if positive else [6, 3, 4, 5, 0],
        path,
        [1, 3, 4] if positive else [],
        5 if positive else 6,
    )
    assert energies[-1] == h[source, source]
    answer = {
        "sector_dimension": len(basis),
        "loading_guide_means": energies,
        "source_calorimeter": energy_counts(start, pieces, rng, 2**18),
        "source_vacancy_reference_energy": 0,
        "complete_arrivals_with_held_gateway": 0,
        "complete_arrivals_with_empty_source": 0,
        "flight": [],
    }
    if positive:
        coeff = taylor_witness(twice, source, np.flatnonzero(target))
        rectangular_paths = factorial(16) // np.prod(
            [7 - i - j for i in range(4) for j in range(4)]
        )
        assert (
            sorted(coeff) == [0, 0, 0, rectangular_paths] and rectangular_paths == 24024
        )
        answer["twice_H_first_target_order"] = 16
        answer["target_coefficients_by_weak_site"] = {
            str(basis[i][1]): int(x)
            for i, x in zip(np.flatnonzero(target), coeff, strict=True)
        }
    for t in TIMES:
        state = vv @ (np.exp(-1j * t * evals) * vv[source, :])
        if t == 1:
            assert np.linalg.norm(state - expm_multiply(-1j * h, start)) < 2e-11
        probs = abs(state) ** 2
        assert abs(probs.sum() - 1) < 2e-12
        assert abs(np.vdot(state, h @ state).real - energies[-1]) < 2e-10
        pcomplete, ptarget = float(probs[received].sum()), float(probs[target].sum())
        # Exclusive bank: occupancy and contiguity; the exact target is one
        # additional joint bit on each terminal trial, sampled conditionally.
        distribution = np.bincount(
            categories, weights=probs, minlength=2 * (len(emission[0]) + 2)
        )
        counts = rng.multinomial(SHOTS, distribution / distribution.sum())
        all_contiguous = 2 * (len(emission[0]) + 1) + 1
        target_count = int(
            rng.binomial(
                counts[all_contiguous],
                np.clip(ptarget / distribution[all_contiguous], 0, 1),
            )
        )
        # A posteriori amplitude budget for eigensystem residuals. Extra margin
        # covers ordinary double evaluation; the integer witness is separate.
        err = orthogonality + t * residual * (1 + orthogonality) + 5e-12 * (1 + t / 512)
        data = {
            "clock_exposure": t,
            "complete_remote_probability": number(pcomplete),
            "exact_remote_target_probability": number(ptarget),
            "complete_probability_error_budget": number(
                2 * sqrt(pcomplete) * err + err**2
            ),
            "starts": SHOTS,
            "by_remote_occupancy_noncontiguous_then_contiguous": counts.reshape(
                -1, 2
            ).tolist(),
            "complete_target_on_one_trial": target_count,
        }
        if t == TIMES[-1] and length == 10:
            labels = [0, 1, 2, 3] if positive else [4]
            data["charge_after_complete_remote_herald"] = charge_meter(
                labels, pcomplete, apparatus, rng
            )
            # Fresh trajectories: project only joint address occupancy, preserving
            # the colour determinant and coherence between permitted weak addresses.
            post = np.where(target, state, 0) / sqrt(ptarget)
            data["post_target_calorimeter"] = energy_counts(
                post, pieces, rng, CHARGE_ATTEMPTS, ptarget
            )
            data["post_target_exact_mean"] = number(np.vdot(post, h @ post).real)
            if positive:
                heralds = int(rng.binomial(CHARGE_ATTEMPTS, pcomplete))
                data["random_colour_pair_odd_after_complete_herald"] = [
                    heralds,
                    heralds,
                ]
        answer["flight"].append(data)
    if positive and length == 10:
        # Independent Padé scaling and squaring on the full guarded operator.
        # Subtracting 32 I affects only a global phase. Reuse the propagator
        # eight times, with no intermediate observation.
        step = expm(-512j * (h.toarray() - 32 * np.eye(len(basis))))
        state = start
        by_time = {record["clock_exposure"]: record for record in answer["flight"]}
        for count in range(1, 9):
            state = step @ state
            if count in (1, 8):
                clock = 512 * count
                prob = np.linalg.norm(state[received]) ** 2
                assert abs(prob - by_time[clock]["complete_remote_probability"]) < 1e-16
                by_time[clock]["independent_pade_complete_probability"] = number(prob)
    return answer


def run():
    birth, minimal, guarded, bookings = source_chart()
    rng = np.random.default_rng(SEED)
    bench = sheet()
    answer = {
        "birth": birth,
        "bookings_station_port": bookings,
        "held_filling_receipt_sha256": sha256(
            (HERE / "quark-channels.json").read_bytes()
        ).hexdigest(),
        "seed": SEED,
        "exchange_clock_times": list(TIMES),
        "guides": {},
    }
    for name, path in (("minimal", minimal), ("guarded", guarded)):
        answer["guides"][name] = {
            "positive_three_colours_and_upper": flight(path, True, rng, bench),
            "negative_one_lower": flight(path, False, rng, bench),
        }
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.verify:
        if data != json.loads(OUT.read_bytes()):
            raise SystemExit(
                "Detectors or eigensystem differ from the stored run. Use the documented RER environment."
            )
        print(
            "Verified four releases, exact 16-hop joint arrivals, signed remote charges and seam calorimeters."
        )
    else:
        OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
