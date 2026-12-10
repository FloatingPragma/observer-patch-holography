"""Signed cut and colour-pair meters on an electrically dressed neutral singlet."""

import argparse
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import asin, ceil, floor, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, orth
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from ....electric import CHARGE_THIRDS, swap_term
from ...row_02.charged_recoil_grating import closed_rims as rings
from ...row_13.tagged_composites import pairings, singlet

HERE = Path(__file__).resolve().parent
SOURCE = rings.TARGET[:8]
WIDTH = len(SOURCE)
SHOTS = 2**22
# At most 96 reported scalar means; each count uses a separate deterministic seed.
EPS = sqrt(log(2 * 96 / 0.01) / (2 * SHOTS)) + 2e-12


def bounded_meter(label, values, weights, incident=None):
    """Record a bounded pointer with its histogram and outward joint confidence interval."""
    weights = np.clip(weights, 0, None)
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights) / sum(weights)
    seed = int.from_bytes(sha256(label.encode()).digest()[:16], "big")
    n = SHOTS if incident is None else incident
    counts = np.random.default_rng(seed).multinomial(n, weights)
    mean = float(counts @ values) / n
    radius = float(np.ptp(values)) * (EPS * sqrt(SHOTS / n))
    return {
        "values": values.round(9).tolist(),
        "counts": counts.tolist(),
        "interval_millionths": [
            floor(max(min(values), mean - radius) * 1e6),
            ceil(min(max(values), mean + radius) * 1e6),
        ],
    }


def enrol(archive):
    local_manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert sha256(local_manifest.read_bytes()).hexdigest() == rings.MANIFEST
    saved = json.loads((rings.HERE / "closed-enrollment.json").read_text())
    assert saved["manifest_sha256"] == rings.MANIFEST
    if archive is not None:
        assert rings.enroll(archive) == saved
    rows = saved["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    return [
        next(r for r in rows if r[:2] == [a, b])
        for a, b in zip(rings.TARGET, rings.TARGET[1:])
    ]


def make_registers(charged=False):
    colours = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    matching = list(pairings(tuple(range(6))))
    tensors = [singlet(m) for m in matching]
    v = np.array([[tensor.get(c, 0) for tensor in tensors] for c in colours], dtype=int)
    gram = v.T @ v
    assert np.array_equal(gram @ gram, 144 * gram)
    assert np.all(np.diag(gram) == 48) and np.trace(gram) // 144 == 5
    # These five independent integer columns span the six-stock colour singlets.
    independent = []
    for column in range(v.shape[1]):
        trial = v[:, independent + [column]]
        if np.linalg.matrix_rank(trial) > len(independent):
            independent.append(column)
    assert len(independent) == 5
    placements = list(
        permutations(range(WIDTH), 2) if charged else combinations(range(WIDTH), 2)
    )
    words = []
    for weak in placements:
        for c in colours:
            labels = iter(c)
            words.append(
                tuple(
                    (4 if charged and i == weak[1] else 5)
                    if i in weak
                    else next(labels)
                    for i in range(WIDTH)
                )
            )
    words = np.array(words, dtype=int)
    address = {tuple(w): i for i, w in enumerate(words)}
    charge = np.array(CHARGE_THIRDS)[words]
    flux = np.cumsum(charge, axis=1)[:, :-1]
    assert np.all(charge.sum(axis=1) == (3 if charged else 0))
    twice_exchange = csr_matrix((len(words), len(words)), dtype=int)
    for j in range(WIDTH - 1):
        moved = words.copy()
        moved[:, [j, j + 1]] = moved[:, [j + 1, j]]
        dest = np.array([address[tuple(w)] for w in moved])
        for a, b, f in set(zip(words[:, j], words[:, j + 1], flux[:, j])):
            term = swap_term(int(a), int(b), int(f))
            subset = (words[:, j] == a) & (words[:, j + 1] == b) & (flux[:, j] == f)
            assert (term.left, term.right, term.amplitude) == (b, a, 1)
            assert np.all(flux[dest[subset], j] == term.flux)
        assert np.array_equal(
            np.delete(flux[dest], j, axis=1), np.delete(flux, j, axis=1)
        )
        swap = csr_matrix(
            (np.ones(len(words), dtype=int), (dest, np.arange(len(words)))),
            shape=twice_exchange.shape,
        )
        twice_exchange += eye(len(words), format="csr", dtype=int) - swap
    cols = v[:, independent]
    lift = kron(eye(len(placements)), orth(cols), format="csr")
    int_lift = kron(eye(len(placements), dtype=int), cols, format="csr")
    return charge, flux, v, matching, placements, lift, int_lift, twice_exchange


def inertia_below(integer_operator, metric, numerator, denominator):
    """Exact symmetric Bareiss elimination; signs of consecutive minors give LDL inertia."""
    m = (denominator * integer_operator - 18 * numerator * metric).astype(object)
    previous = 1
    count = 0
    for k in range(m.shape[0]):
        pivot = m[k, k]
        assert pivot != 0
        count += pivot * previous < 0
        if k + 1 < m.shape[0]:
            lower = m[k + 1 :, k]
            block = pivot * m[k + 1 :, k + 1 :] - np.outer(lower, lower)
            # Exact division is the Bareiss determinantal identity at all nonzero pivots.
            m[k + 1 :, k + 1 :] = block // previous
        previous = pivot
    return int(count)


def histogram(label, meter, pd, unit=3):
    values, bins = np.unique(meter, return_inverse=True)
    return bounded_meter(label, values / unit, np.bincount(bins, weights=pd))


def material_fringe(label, probability):
    return bounded_meter(label, [0.0, 1.0], [1 - probability, probability])


def certify_pair_bound(vector, h18, embedding, matching_columns, cutoff, energy):
    """Bound every adaptive matching effect on the exact lowest singlet line."""
    from fractions import Fraction

    block = embedding[:90, :5].toarray()
    coefficients = np.linalg.lstsq(block, vector.reshape(-1, 90).T, rcond=None)[0].T
    order = np.rint(1e8 * coefficients).astype(np.int64)
    z = np.asarray(embedding @ order.ravel(), dtype=np.int64)
    norm = sum(int(a) ** 2 for a in z)
    label = round(energy * 1e6)
    residual = 10**6 * np.asarray(h18 @ z, dtype=np.int64) - 18 * label * z
    residual_sq = Fraction(sum(int(a) ** 2 for a in residual), (18 * 10**6) ** 2 * norm)
    gap = Fraction(*cutoff) - Fraction(label, 10**6)
    # The invariant trial vector lies in the singlet sector. Its weight on all
    # other lines is at most ||(H-label)z||²/gap² after normalisation.
    assert gap > 0 and residual_sq * 10**10 < gap**2
    overlaps = z.reshape(-1, 90).astype(object) @ matching_columns.astype(object)
    best = Fraction(
        sum(int(max(abs(v) for v in row)) ** 2 for row in overlaps), 48 * norm
    )
    # Uniform trace-distance bound applies even if each weak placement chooses
    # a different matching, because the complete event is one 0-1 projector.
    return [floor(best * 10**6) - 10, ceil(best * 10**6) + 10]


def acquire_case(case, electric_gain, registers, action_error):
    charge, flux, v, match, placed, lift, int_lift, twice_exchange = registers
    # In integer thirds the deposited c4 work is F^2/18 on each active edge.
    eighteen_h = 9 * twice_exchange + diags(
        electric_gain * np.sum(flux**2, axis=1), dtype=int
    )
    small = (lift.T @ eighteen_h @ lift).toarray() / 18
    energy, eig = eigh(small)
    assert np.linalg.norm(eigh(small, eigvals_only=True) - energy) < 1e-10
    h = eighteen_h / 18
    gs = np.asarray(lift @ eig[:, 0])
    assert np.linalg.norm(h @ gs - energy[0] * gs) < 1e-10
    # Cross-check the number accepted by a finite energy window with integer arithmetic.
    hi = (2, 1) if electric_gain else (9, 10)
    exact = (int_lift.T @ eighteen_h @ int_lift).toarray().astype(int)
    metric = (int_lift.T @ int_lift).toarray().astype(int)
    assert inertia_below(exact, metric, *hi) == 1
    assert energy[0] < hi[0] / hi[1] < energy[1]
    # The mixture of the fifteen commissioned matching singlets equals the rank-five
    # maximally mixed singlet. Each placement shares that colour word in sorted order.
    start = np.tile(np.eye(5), (len(placed), 1)) / sqrt(len(placed))
    accepted = float(np.mean((eig[:, 0] @ start) ** 2))
    herald = material_fringe(case + "/herald", accepted)
    pd = gs**2
    cuts = {}
    for n in (1, 2, 3):
        meter = flux[:, WIDTH - n - 1] - flux[:, n - 1]
        assert np.array_equal(meter, charge[:, n : WIDTH - n].sum(axis=1))
        cuts[str(WIDTH - 2 * n)] = histogram(case + "/cut/" + str(n), meter, pd)
    # Independent matter detector. Draw the owner with calibrated cosine weights,
    # ask if it holds the lower stock, and predict this yes/no rate from seam counts.
    w = np.cos((np.arange(WIDTH) - (WIDTH - 1) / 2) * np.pi / WIDTH)
    low_probability = float(pd @ ((charge == -3) @ w) / w.sum())
    held = material_fringe(case + "/held", low_probability)
    # A symmetric weight is a sum of the constant and the three nested apertures.
    coeff = np.diff(w[:4])
    lower = sum(
        c * cuts[str(n)]["interval_millionths"][0] / 1e6
        for c, n in zip(coeff, (6, 4, 2))
    )
    upper = sum(
        c * cuts[str(n)]["interval_millionths"][1] / 1e6
        for c, n in zip(coeff, (6, 4, 2))
    )
    predicted = [(1 - 3 * upper / w.sum()) / 4, (1 - 3 * lower / w.sum()) / 4]
    forecast_fraction = [predicted[0] - EPS, predicted[1] + EPS]
    assert forecast_fraction[0] <= held["counts"][1] / SHOTS <= forecast_fraction[1]
    measured = np.array(held["interval_millionths"]) / 1e6
    assert (
        predicted[0] <= low_probability <= predicted[1]
        and measured[0] <= low_probability <= measured[1]
    )
    pair_joint = ((gs.reshape(len(placed), 90) @ v) ** 2) / 48
    # For every weak placement, select the most likely simultaneous three-odd outcome.
    policy = np.argmax(pair_joint, axis=1)
    best = float(pair_joint.max(axis=1).sum())
    bound = certify_pair_bound(gs, eighteen_h, int_lift, v, hi, energy[0])
    assert bound[0] <= best * 1e6 <= bound[1]
    pair_meter = material_fringe(case + "/adaptive_pairs", best)
    # Check all three parity measurements by actual pair permutations on the six colours.
    colours = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    lookup = {c: i for i, c in enumerate(colours)}
    checked = 0.0
    for i, j in enumerate(policy):
        out = gs.reshape(len(placed), 90)[i].copy()
        for a, b in match[j]:
            sw = []
            for c in colours:
                p = list(c)
                p[a], p[b] = p[b], p[a]
                sw.append(lookup[tuple(p)])
            out = (out - out[sw]) / 2
        checked += out @ out
    assert abs(checked - best) < 1e-12
    wait_records = []
    for actions in (0, 2, 4):
        phases = np.exp(-1j * actions * energy)
        evolved = lift @ (eig @ (phases[:, None] * (eig.T @ start)))
        # The second solver propagates all 2,520 dressed words without a singlet reduction.
        independent = expm_multiply(-1j * actions * h, lift @ start)
        np.testing.assert_allclose(evolved, independent, atol=1e-12, rtol=1e-10)
        p = (abs(evolved) ** 2).mean(axis=1)
        central = flux[:, 4] - flux[:, 2]
        assert np.array_equal(central, charge[:, 3:5].sum(axis=1))
        wait_records.append(
            {
                "dimer_bookings": actions,
                "mean_charge_error_from_hand": round(
                    (4 / 3) * action_error * actions, 9
                ),
                "central_pair": histogram(case + "/time/" + str(actions), central, p),
            }
        )
    return {
        "cutoff_native": f"{hi[0]}/{hi[1]}",
        "exact_lines_below_cutoff": 1,
        "lowest_two_millionths": [round(x * 1e6) for x in energy[:2]],
        "filter_acceptance": herald,
        "seam_cuts": cuts,
        "predicted_weighted_lower_probability_millionths": [
            floor(1e6 * predicted[0]),
            ceil(1e6 * predicted[1]),
        ],
        "forecast_held_fraction_millionths": [
            floor(1e6 * forecast_fraction[0]),
            ceil(1e6 * forecast_fraction[1]),
        ],
        "held_weighted_lower_probability": held,
        "signed_cosine_response_millionths": [floor(lower * 1e6), ceil(upper * 1e6)],
        "optimal_three_pair_probability_millionths": round(best * 1e6),
        "optimized_three_odd_pointer": pair_meter,
        "certified_optimal_probability_millionths": bound,
        "unfiltered_central_pair_by_wait": wait_records,
    }


def spectator_comparison(neutral, charged):
    """Compare matched inventories, including the field to the parked companion."""
    ledgers = {}
    for name, regs, cutoff, net in (
        ("neutral", neutral, (2, 1), 0),
        ("charged", charged, (17, 10), 3),
    ):
        _, flux, _, _, placed, lift, int_lift, twice_exchange = regs
        field = (flux**2).sum(axis=1)
        integer_h = 9 * twice_exchange + diags(field, dtype=int)
        small = (lift.T @ integer_h @ lift).toarray() / 18
        energy, basis = eigh(small)
        gs = lift @ basis[:, 0]
        assert np.linalg.norm(integer_h @ gs / 18 - energy[0] * gs) < 1e-10
        if net:
            metric = (int_lift.T @ int_lift).toarray().astype(int)
            exact = (int_lift.T @ integer_h @ int_lift).toarray().astype(int)
            assert inertia_below(exact, metric, *cutoff) == 1
        start = np.tile(np.eye(5), (len(placed), 1)) / sqrt(len(placed))
        pass_probability = float(np.mean((basis[:, 0] @ start) ** 2))
        accepted = material_fringe("matched/" + name + "/filter", pass_probability)
        odd_probability = float(gs @ (twice_exchange @ gs)) / (2 * (WIDTH - 1))
        assert (
            abs((WIDTH - 1) * odd_probability + gs**2 @ field / 18 - energy[0]) < 1e-12
        )
        experiments = {}
        for distance in (1, 2):
            tag = f"matched/{name}/{distance}"
            odd = material_fringe(tag + "/odd", odd_probability)
            # The two spectator sites are occupied in both arms. d successive
            # external links carry net in integer thirds and every other link has zero.
            bank = histogram(tag + "/field", field + distance * net**2, gs**2, unit=18)
            total = [
                (WIDTH - 1) * odd["interval_millionths"][i]
                + bank["interval_millionths"][i]
                for i in (0, 1)
            ]
            experiments[str(distance)] = {
                "uniform_bond_odd": odd,
                "electric_work_including_companion": bank,
                "whole_energy_millionths": total,
            }
        ledgers[name] = {
            "net_target_thirds": net,
            "internal_cutoff": f"{cutoff[0]}/{cutoff[1]}",
            "filter_acceptance": accepted,
            "work_banks": experiments,
        }
    differences = []
    for distance in ("1", "2"):
        neutral_band = ledgers["neutral"]["work_banks"][distance][
            "whole_energy_millionths"
        ]
        charged_band = ledgers["charged"]["work_banks"][distance][
            "whole_energy_millionths"
        ]
        differences.append(
            [neutral_band[0] - charged_band[1], neutral_band[1] - charged_band[0]]
        )
    gap_forecast = [x - 500_000 for x in differences[0]]
    assert max(gap_forecast[0], differences[1][0]) < min(
        gap_forecast[1], differences[1][1]
    )
    return {
        "source_stock_counts_each_colour_weak_upper_weak_lower": [2, 2, 2, 2, 2],
        "companion_sites": rings.TARGET[8:10],
        "branches": ledgers,
        "neutral_minus_charged_with_companion_at_one_two_millionths": differences,
        "forecast_second_from_first_millionths": gap_forecast,
    }


def acquire(archive):
    edges = enrol(archive)
    registers = make_registers()
    hand = material_fringe("calibration/dimer", sin(0.5) ** 2)
    action = [2 * asin(sqrt(q / 1e6)) for q in hand["interval_millionths"]]
    action_error = max(abs(q - 1) for q in action)
    physical = acquire_case("electric", 1, registers, action_error)
    exchanged = acquire_case("exchange", 0, registers, action_error)
    # Removing inter-placement coherence from the source leaves the identity on the
    # complete singlet multiplicity times placement: exact stationarity for BOTH laws.
    charge, flux, v, match, placed, lift, _, _ = registers
    dephased = np.asarray(lift.multiply(lift).sum(axis=1)).ravel() / lift.shape[1]
    assert np.max(abs(dephased @ charge)) < 1e-12
    dephased_meter = histogram("dephased/4", flux[:, 4] - flux[:, 2], dephased)
    prepared = float((v[:, 0] @ v[:, 0]) ** 2 / 48**2)
    assert prepared == 1
    forced = material_fringe("prepared_known_pair", prepared)
    return {
        "release": "20261203-electric-seams-v1",
        "level": 202,
        "core_radius": 7904,
        "manifest_sha256": rings.MANIFEST,
        "archive_geometry": "open segment in one actual enrolled circuit; both end contacts and unused links parked",
        "observers": SOURCE,
        "dimer_owners": rings.REFERENCE[:2],
        "dimer_neutral_transfer": hand,
        "exchange_action_per_dimer_booking_millionths": [
            floor(action[0] * 1e6),
            ceil(action[1] * 1e6),
        ],
        "archived_surveyed_gate_rows": edges,
        "shots_per_meter": SHOTS,
        "electric_singlet": physical,
        "electric_work_parked": exchanged,
        "dephased_input_central_pair_at_four": dephased_meter,
        "prepared_matching_parity_positive_control": forced,
        "matched_stock_work": spectator_comparison(
            registers, make_registers(charged=True)
        ),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    report = acquire(args.archive)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(report, indent=2) + "\n")
    if args.verify:
        assert report == json.loads(path.read_text()), "Neutral profile receipt differs"
    if not args.write and not args.verify:
        print(json.dumps(report, indent=2))
