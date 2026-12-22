"""Compare a fixed receiving arm with the complete retained-source instrument."""

import argparse
from collections import Counter, deque
from decimal import Decimal, ROUND_HALF_EVEN
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.reference import operators
from ..particle_hole.__main__ import branches, references
from ..observer_time.__main__ import registered_generator
from ..acceptance_controls.__main__ import generator, partial

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "particle_hole" / "results.json"
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
LEVELS = tuple(product(range(2), range(3)))
PAIR = tuple(product(LEVELS, repeat=2))
TOL = 2e-12


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def spectrum_and_census():
    """Recompute every probability, including zero cells, in the archived source basis."""
    modes, levels, _ = references()
    basis = np.column_stack(modes)
    pair_basis = np.kron(basis, basis)
    source_h = registered_generator()
    for b, m in enumerate(modes):
        diagonal = m.conj().T @ source_h @ m
        close(diagonal - diagonal[0, 0] * np.eye(3), np.diag(levels[b]))
    archive = json.loads(ARCHIVE.read_bytes())
    for field, source_file in (("law_sha256", Path(law.__file__)),
                               ("protocol_sha256", HERE.parent / "particle_hole/PROTOCOL.md")):
        if archive[field] != sha256(source_file.read_bytes()).hexdigest():
            raise ValueError("Changed source law or enrollment protocol")
    hosts = archive["reference_rows"]
    if len(hosts) != len(PAIR):
        raise ValueError("Incomplete host enrollment")
    for row, ((a, i), (b, j)) in zip(hosts, PAIR, strict=True):
        if row["record"] != [a, i, b, j] or row["cold_pair_eligible"] is not (i == j == 0 and a != b):
            raise ValueError("Changed host enrollment")
        close(row["probability"], 1 / len(PAIR))
    rows = archive["source_rows"]
    archived = {(tuple(row["input"]), row["source_sign"], tuple(row["output"])):
                row for row in rows}
    if len(archived) != len(rows):
        raise ValueError("Duplicate enrolled source outcome")

    close(generator(0), np.zeros((6, 6)))
    result = []
    for sign, kraus in enumerate(branches((0, 1))):
        probabilities = sum(abs(pair_basis.conj().T @ k @ pair_basis) ** 2 for k in kraus)
        setting = np.sqrt(2) if sign else 0.
        parity = (np.eye(36) + (1 - 2 * sign) * SWAP) / 2
        null_ops = law.pair_kraus(partial(0., 1., setting))
        null_probs = sum(abs(pair_basis.conj().T @ k @ parity @ pair_basis) ** 2 for k in null_ops)
        close(null_probs, probabilities)
        # On separately delivered stocks the ordinary service keeps the enrolled
        # eigenmodes for either sign of the independent comparison.
        delivered = law.pair_kraus(law.seam_kraus((0, 1), setting))
        close(sum(abs(pair_basis.conj().T @ k @ pair_basis) ** 2 for k in delivered), np.eye(36))
        for i, src in enumerate(PAIR):
            for j, dst in enumerate(PAIR):
                # The sharp comparison has two amplitudes. Identical rays interfere.
                amplitude = (int(dst == src) + (1 - 2 * sign) * int(dst == src[::-1]))
                units = amplitude ** 2  # units of 1/144 of all original source enrollments
                close(probabilities[j, i], units / 4)
                key = ((*src[0], *src[1]), sign, (*dst[0], *dst[1]))
                if units:
                    if key not in archived:
                        raise ValueError(f"Missing archived source outcome {key}")
                    row = archived.pop(key)
                    close(row["probability"], units / 144)
                    close(row["clock_discrepancy"], 0)
                    if row["output_heterogeneous"] is not (dst[0][0] != dst[1][0]):
                        raise ValueError("Changed source output sectors")
                    result.append((src, sign, dst, units))
    if archived or sum(row[3] for row in result) != 144:
        raise ValueError("Incomplete source census")
    return levels, result


def booking_effects():
    """Pull back all four addressed sector effects through each full 36D channel."""
    effects = [np.kron(a, b) for a, b in product(law.SECTORS, repeat=2)]
    orders = sorted(set(law.LABELLING) | {(b, a) for a, b in law.LABELLING})
    if len(orders) != 60:
        raise ValueError("Expected sixty oriented internal seams")
    for edge in orders:
        ops = [k for branch in branches(edge) for k in branch]
        for effect in effects:
            pulled = sum(k.conj().T @ effect @ k for k in ops)
            close(pulled, (effect + SWAP @ effect @ SWAP) / 2)
    return len(orders)


def fixed_path(level, arm):
    board = federation(level)
    adjacent = {b // 12 if a // 12 == 0 else a // 12
                for a, b in board.external if 0 in (a // 12, b // 12)}
    target = 12 * min(adjacent) + arm
    queue = deque([(arm,)])
    visited = {arm, 1 - arm}
    while queue:
        path = queue.popleft()
        if path[-1] == target:
            return path
        for v in sorted(board.neighbours[path[-1]]):
            if v not in visited:
                visited.add(v)
                queue.append((*path, v))
    raise ValueError("No path avoiding the second source endpoint")


def passage(path, board):
    """All sign-unread permutation branches, merged only by payload location."""
    if (len(path) < 2 or len(set(path)) != len(path)
            or any(not 0 <= p < board.n for p in path)
            or any(v not in board.neighbours[u] for u, v in zip(path, path[1:]))):
        raise ValueError("A fixed route must be a simple path through adjacent ports")
    probabilities = Counter({path[0]: Fraction(1)})
    for u, v in zip(path, path[1:]):
        # A separately delivered witness receives the actual sign-dependent turn.
        for sign in (0, 1):
            witness = np.eye(6) / 6
            close(law.channel(operators(u % 12, v % 12, sign), witness), witness)
        shared = (probabilities[u] + probabilities[v]) / 2
        probabilities[u] = probabilities[v] = shared
    if sum(probabilities.values()) != 1 or probabilities[path[-1]] != Fraction(1, 2 ** (len(path) - 1)):
        raise ValueError("Lost a path outcome")
    return probabilities


def source_counts(census, arm):
    """Summarize enrollment before the independent path, in units of 1/(36 * 144)."""
    totals = Counter()
    by_line = Counter()
    for hosts, (src, sign, out, weight) in product(PAIR, census):
        totals["all"] += weight
        cold_hosts = all(level == 0 for _, level in hosts) and hosts[0][0] != hosts[1][0]
        if not cold_hosts:
            totals["ineligible_host"] += weight
            continue
        words = tuple(b for b, _ in hosts)
        before = tuple(b for b, _ in src)
        after = tuple(b for b, _ in out)
        if before not in (words, words[::-1]):
            totals["homogeneous_source"] += weight
            continue
        label = "opposite" if before == words[::-1] else "uncharged"
        if all(k == 0 for _, k in src):
            totals[label + "_ground"] += weight
            if after == words:
                totals[label + "_ground_restored"] += weight
            if out[arm][1] > 0:
                raise ValueError("Positive ground-pair output")
        if src[arm][1] != 0 or src[1-arm][1] == 0:
            continue
        totals[label + "_cold_arm_hot_partner"] += weight
        totals[label + ("_restored" if after == words else "_nonrestored")] += weight
        sector, line = out[arm]
        if line > 0:
            totals[label + "_energy"] += weight
            neutral = sector == words[arm]
            totals[label + ("_neutral_energy" if neutral else "_charged_energy")] += weight
            by_line[label, sector, line, sign] += weight
            if out[arm] != src[1-arm] or out[1-arm] != src[arm]:
                raise ValueError("Unaccounted for hot payload")
    if totals["all"] != 5184:
        raise ValueError("Lost original starts")
    for label in ("opposite", "uncharged"):
        for key in ("neutral_energy", "charged_energy", "energy"):
            totals.setdefault(label + "_" + key, 0)
    for b, line, sign in product(range(2), (1, 2), range(2)):
        if by_line["opposite", b, line, sign] != by_line["uncharged", b, line, sign]:
            raise ValueError("Charge-blind spectra differ between matched populations")
    return {"units_of_1_over_5184": dict(sorted(totals.items())),
            "hot_arrivals_before_path_by_input_sector_level_and_sign":
                {f"{label}/{b}/{line}/{sign}": n for (label, b, line, sign), n in sorted(by_line.items())}}


def terminal_counts(census, arm, path, destination, *, energy_on=True):
    """Coarse-grain complete original-start fates by source and receiver observations."""
    size = 2 ** (len(path) - 1)
    if (not set(destination).issubset(path) or sum(destination.values()) != 1
            or any(weight < 0 or (weight * size).denominator != 1 for weight in destination.values())):
        raise ValueError("Invalid path weights")
    home = int(size * destination.get(path[0], 0))
    remote = int(size * destination.get(path[-1], 0))
    locations = (("home", home), ("corridor", size-home-remote), ("receiver", remote))
    all_starts = Counter()
    matched = Counter()
    for hosts, (src, _, out, weight) in product(PAIR, census):
        words = tuple(b for b, _ in hosts)
        eligible = all(k == 0 for _, k in hosts) and words[0] != words[1]
        before = tuple(b for b, _ in src)
        after = tuple(b for b, _ in out)
        cold = (words[arm], 0)
        for location, multiplicity in locations:
            if not multiplicity:
                continue
            amount = weight * multiplicity
            received = out[arm] if location == "receiver" else cold
            occupied = out[arm] if location == "home" else cold
            other = out[1-arm]
            restored = occupied[0] == words[arm] and other[0] == words[1-arm]
            corridor = out[arm] if location == "corridor" else cold
            final_levels = sorted(x for x in (occupied, other, corridor, received) if x[1])
            if final_levels != sorted(x for x in src if x[1]):
                raise ValueError("Energy-bearing levels lost or created in the source frame")
            channel = ("neutral" if received[0] == cold[0] else "charged",
                       "positive" if received[1] and energy_on else "zero")
            all_starts["/".join(channel)] += amount
            if eligible and src[arm][1] == 0 and src[1-arm][1] and before in (words, words[::-1]):
                population = "opposite" if before == words[::-1] else "uncharged"
                key = (population, "restored" if after == words else "unrestored",
                       "restored" if restored else "unrestored", *channel)
                matched["/".join(key)] += amount
    denominator = 5184 * size
    if sum(all_starts.values()) != denominator or sum(matched.values()) != 32 * size:
        raise ValueError("Lost a source or receiver class")
    return {"denominator": denominator, "all_original_starts": dict(sorted(all_starts.items())),
            "cold_arm_hot_partner_by_input_postcontact_and_terminal_pair_then_detector":
                dict(sorted(matched.items()))}


def comparison_channel():
    # A unitary change of Kraus basis identifies the channel on every spectator.
    identity = np.eye(36)
    plus, minus = (identity + SWAP) / 2, (identity - SWAP) / 2
    close(plus @ minus, np.zeros_like(identity))
    close(plus @ plus, plus)
    close(minus @ minus, minus)
    close(plus + minus, identity)
    close(plus - minus, SWAP)
    close(SWAP.conj().T @ SWAP, identity)


def coherent_arrivals(arm, passage_probability):
    """Terminal +/-/other probabilities without a source-sign or orbital-level selection."""
    if arm not in (0, 1) or not 0 <= passage_probability <= 1:
        raise ValueError("Invalid receiving arm or arrival probability")
    modes, gaps, _ = references()
    result = {}
    q = sp.Rational(passage_probability.numerator, passage_probability.denominator)
    for band, basis in enumerate(modes):
        # Closed form from the ordered seam's two conjugate icosahedral frames.
        gap = sp.pi * sp.sqrt(3) * (sp.sqrt(5) + (1 if band == 0 else -1)) / 20
        close(gaps[band][2] - gaps[band][1], float(gap))
        ground, low, high = basis.T
        hot = (low + high) / np.sqrt(2)
        cold = modes[1-band][:, 0]
        for case in ("native", "turn_off", "incoherent"):
            densities = []
            inputs = (low, high) if case == "incoherent" else (hot,)
            for v in inputs:
                pair = np.kron(cold, v) if arm == 0 else np.kron(v, cold)
                densities.append(np.outer(pair, pair.conj()))
            initial = sum(densities) / len(inputs)
            source = branches((0, 1), turn_enabled=(case != "turn_off"))
            returned = sum(law.channel(kraus, initial) for kraus in source)
            local = law.marginals(returned)[arm]
            remote = float(q) * local + float(1-q) * np.outer(ground, ground.conj())
            banks = {}
            x, y = (1 + sp.cos(gap)) / 2, -sp.sin(gap) / 2
            if case == "turn_off":
                x, y = 1, 0
            if case == "incoherent":
                x, y = 0, 0
            for axis, phase, component in (("X", 1., x), ("Y", 1j, y)):
                rays = [(low + sign * phase * high) / np.sqrt(2) for sign in (1, -1)]
                projectors = [np.outer(ray, ray.conj()) for ray in rays]
                projectors.append(np.eye(6) - sum(projectors))
                prob = [law.probability(remote, effect) for effect in projectors]
                close(sum(prob), 1)
                exact = (q * (1 + component) / 4, q * (1 - component) / 4, 1 - q / 2)
                np.testing.assert_allclose(prob, [float(v) for v in exact], atol=2e-14, rtol=0)
                # Dyadic probabilities can be exactly halfway between printed decimals.
                # Round the certified formula, keeping the matrix test above independent.
                banks[axis] = [
                    float(Decimal(str(sp.N(v, 50))).quantize(Decimal("1e-14"), rounding=ROUND_HALF_EVEN))
                    for v in exact
                ]
            result[f"{band}/{case}"] = banks
    return result


def run():
    levels, native = spectrum_and_census()
    # Measure separate setting specimens on copies of each pure source input.
    # Its AB sign has the same law; independently delivered eigenstocks keep their levels.
    separate = [(src, sign, src, units) for src, sign, _, units in native]
    comparison_channel()
    native_counts = [source_counts(native, a) for a in range(2)]
    routes = []
    by_length = {}
    for level, arm in product(range(3), range(2)):
        path = fixed_path(level, arm)
        board = federation(level)
        loc = passage(path, board)
        # The receiving hand uses the same ordered local seam as the source hand.
        owner_base = 12 * (path[-1] // 12)
        if owner_base + 1 not in board.neighbours[owner_base]:
            raise ValueError("Missing receiving clock seam")
        clock_edge = (owner_base % 12, (owner_base + 1) % 12)
        gamma, delta = law.cell_seam_terms(clock_edge)
        receiving_h = -law.THETA * (1j * np.sqrt(2) * gamma + 2 * delta)
        close(receiving_h, registered_generator())
        length = len(path) - 1
        observation = {
            "coherent_launch_remote_plus_minus_other": coherent_arrivals(arm, loc[path[-1]]),
            "receiver_counts": {
                "native": terminal_counts(native, arm, path, loc),
                "separate_source": terminal_counts(separate, arm, path, loc),
                "no_path": terminal_counts(native, arm, path, {path[0]: 1}),
                "zero_generator": terminal_counts(native, arm, path, loc, energy_on=False),
            },
        }
        if by_length.setdefault(str(length), observation) != observation:
            raise ValueError("Different finite detector laws on equal-length routes")
        routes.append({"level": level, "arm": arm, "path": list(path),
                       "length": length,
                       "payload_probability_by_address": {str(v): str(loc[v]) for v in path},
                       "opposite_pair_neutral_energy_per_original_start":
                           str(loc[path[-1]] * native_counts[arm]["units_of_1_over_5184"]["opposite_neutral_energy"] / 5184)})
    return {"source_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "source_enrollments": len(PAIR), "joint_cells_checked": 2 * len(PAIR)**2,
            "nonzero_source_outcomes": len(native), "oriented_internal_seams": booking_effects(),
            "positive_clock_gaps_by_sector": [[round(float(x), 12) for x in band[1:]] for band in levels],
            "native_by_arm": native_counts, "observations_by_path_length": by_length,
            "separate_delivery_by_arm": [source_counts(separate, a) for a in range(2)], "routes": routes}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true", help="write the calculated finite receipt")
    args = cli.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    receipt = HERE / "results.json"
    if args.write:
        receipt.write_bytes(result.encode())
    elif result != receipt.read_text(encoding="utf-8"):
        raise SystemExit("Fixed-receiver result differs from the recorded calculation")
    print("Verified the complete source census, sector effects and six fixed receiving routes.")
