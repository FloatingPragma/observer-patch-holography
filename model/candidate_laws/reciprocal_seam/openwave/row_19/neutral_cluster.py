"""Herald and challenge a neutral five-stock comparison on complete v3 sphere receipts."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import LOADS, charged_write
from ..row_01.regional_moments import calibrated_turns
from ..row_02.herald import quiet_return, require
from ..row_04 import free_meter
from ...thermal_probes.work.work_probe import instrument, observed


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "neutral-cluster.json"
SEED = 2026120219
TRIALS = 25000


def surveyed_windows(spec):
    """Select by two-ended receipts and graph connectivity, before opening a meter."""
    _, births, _ = free_meter.release(free_meter.RUNS, spec)
    archive = free_meter.RUNS / spec["archive"]
    require(sha256(archive.read_bytes()).hexdigest() == spec["archive_sha256"], "Wrong archive")
    with np.load(archive, allow_pickle=False) as data:
        neighbors, rows = data["neighbors"].tolist(), data["primary_rows"]
    history = observed(lambda site: (neighbors[site], rows[site]))
    windows = []
    for first, second, _, _ in births:
        pair = int(first), int(second)
        rank = next(e[0] for e in history(pair[0])[2] if e[4] and e[1] == pair[1])

        def future(site):
            return [e for e in history(site)[2] if e[0] > rank]

        if not all(future(site) for site in pair):
            continue
        clusters = {frozenset(pair)}
        for _ in range(3):
            clusters = {
                old | {peer} for old in clusters for site in old
                for _, peer, *_ in history(site)[2]
                if peer not in old and history(peer)[0] == 1 and future(peer)
            }
        for cluster in clusters:
            three = sorted(cluster - set(pair))
            windows.append((pair, rank, three))
    result = {"level": spec["level"], "observers": spec["observers"],
              "archive_sha256": spec["archive_sha256"], "eligible_overlapping_windows": len(windows)}
    if not windows:
        return result
    pair, rank, three = min(windows)
    sites = [*pair, *three]
    contacts = {}
    for site in sites:
        later = [e for e in history(site)[2] if e[0] > rank]
        require(later and all(e[2] == 1 and e[4] == 0 for e in later), "Occupied site changed")
        contacts[str(site)] = [dict(dependency_rank=r, peer=p, own_load=a, peer_load=b)
                               for r, p, a, b, _ in later]
    internal_edges = sorted({tuple(sorted((site, e[1]))) for site in sites
                             for e in history(site)[2] if e[1] in sites})
    result["selected"] = {"strict_pair": list(pair), "formation_rank": rank,
                          "three_initial_singles": three, "internal_enrolled_seams": internal_edges,
                          "subsequent_quiet_contacts_by_owner": contacts}
    energy = instrument(history, sites)
    # Both outcomes are supported on the exact same five local sharp loads.
    # The complete declared bond meter includes each incident external seam.
    loads = tuple(history(site)[1] for site in sites)
    require(loads == (1,)*5, "Terminal sharp support changed")
    result["passive_selected_and_rejected_half_units"] = {
        model: [energy(loads, model), energy(loads, model)] for model in ("site", "bond")
    }
    return result


def sign_projection():
    # The six signed permutations are the sign representation of S3.
    # Only the all-colour subspace has passed the three local filters.
    tensor = np.arange(27).reshape(3, 3, 3)
    antisym = sp.zeros(27)
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        indices = tensor.transpose(perm).ravel().tolist()
        antisym += (-1)**inversions * sp.eye(27).extract(indices, range(27))/6
    require(antisym.H == antisym and antisym**2 == antisym and antisym.rank() == 1,
            "Colour comparison is not the determinant projector")
    return np.array(antisym, dtype=float)


def signed_challenges(projector):
    colour_frame, _ = oriented_cell_frames()
    axes = np.array(colour_frame.evalf(), dtype=float).T
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    weak_gates, _, charge3 = calibrated_turns()
    require(charge3 == [0, 1, 1, 1, 0, -3, -3], "Charge calibration changed")
    source = free_meter.channels()[0, 2]
    weak_codes = [7*i+j for i in (4, 5) for j in (4, 5)]
    weak = source[np.ix_(weak_codes, weak_codes)]
    psi = np.array([0, 1, -1, 0])/np.sqrt(2)
    require(np.allclose(weak, np.outer(psi, psi)), "Strict formation is not a weak determinant")
    rejected = (np.eye(27)-projector)/26
    challenge_probabilities = []
    errors = []
    for port, (x, y, z) in enumerate(axes):
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        direction = (np.eye(3)-np.outer(axes[port], axes[port])-1j*cross)/2
        for sign_id, sign in enumerate((1, -1)):
            angle = sign*np.pi/6
            colour = np.eye(3)+(np.exp(1j*angle)-1)*direction
            weak_gate = weak_gates[2*port+sign_id]
            for repetitions in (1, 6):
                c = np.linalg.matrix_power(colour, repetitions)
                w = np.linalg.matrix_power(weak_gate, repetitions)
                colour_word = np.kron(c, np.kron(c, c))
                weak_word = np.kron(w, w)
                weak_response = np.trace(weak @ weak_word)
                errors.append(float(np.linalg.norm(weak_response*colour_word@projector-projector)))
                errors.append(float(np.linalg.norm(weak_word@psi-weak_response*psi)))
                if repetitions == 6:
                    plus = (1+(weak_response*np.trace(rejected@colour_word)).real)/2
                    challenge_probabilities.append(plus)
    require(max(errors) < 1e-12 and np.allclose(challenge_probabilities, 6/13),
            "Collective pulse or complement control differs")
    return {"signed_ports": len(weak_gates), "pulse_lengths_each": [1, 6],
            "selected_collective_X_plus": "1", "rejected_collective_X_plus_after_six": "6/13",
            "largest_operator_residual_below": "1e-12", "three_times_Q_per_stock": charge3}


def energy_readings():
    # The site instrument gap is two half-units. Subtract one vacancy per site,
    # then add a multiple of the total sharp load. Every blank seam write can
    # be checked directly, including the quiet intermediate write before unwrite.
    columns = 0
    for a, b in product(range(len(LOADS)), repeat=2):
        outputs = charged_write(a, b)
        require(outputs and all(LOADS[i]+LOADS[j] == LOADS[a]+LOADS[b]
                                for _, _, i, j in outputs), "Seam changes total load")
        columns += 1
    fits = []
    for offset in (0, 1):
        # Equivalent to the vacancy-subtracted site assignment plus
        # (offset + 1/2) times total load.
        energy = [q*(q-1)//2 + offset*q for q in (0, 1, 2)]
        calibration = energy[0]+energy[2]-2*energy[1]
        require(calibration == 1, "Formation work calibration changed")
        fits.append({"uniform_extra_energy_per_load_in_gaps": offset, "load_0_1_2_energies": energy,
                     "formation_weight_gain_in_gaps": calibration,
                     "neutral_region_minus_five_vacancies_in_gaps": 5*(energy[1]-energy[0])})
    return {"native_blank_seam_columns_conserving_total_load": columns, "site_meter_completions": fits}


def run():
    projector = sign_projection()
    challenge = signed_challenges(projector)
    specs = json.loads((free_meter.RUNS/"manifest.json").read_text())["runs"][:3]
    require([s["level"] for s in specs] == [1, 2, 3], "Different experimental levels")
    panels = [surveyed_windows(s) for s in specs]
    generator = np.random.default_rng(SEED)
    for panel in panels:
        if "selected" not in panel:
            continue
        colour = int(generator.binomial(TRIALS, 27/125))
        herald = int(generator.binomial(colour, 1/27))
        fail = colour-herald
        plus = int(generator.binomial(fail, 6/13))
        panel["simulated_added_meter_counts"] = {
            "preparations": TRIALS, "all_three_colour": colour, "sign_herald": herald,
            "selected_repeat_yes_after_registered_quiet_contacts": herald,
            "six_turn_X_plus_given_sign_herald": herald, "six_turn_X_plus_given_colour_and_rejection": plus,
            "six_turn_X_trials_given_colour_and_rejection": fail}
    return {"law": "Reciprocal Seam v3", "seed": SEED, "quiet_identity_columns": quiet_return(),
            "native_record_scope": "Sharp loads and mutually confirmed contact histories of the stated spheres.",
            "added_instrument_scope": "Matched replicas, independent I5/5 for each originally single stock, common port frame, three colour filters, collective nondestructive S3 sign comparison and a common controlled-word X readout.",
            "probabilities": {"all_three_colour": "27/125", "sign_given_all_colour": "1/27",
                              "sign_per_preparation": "1/125", "sign_repeat_given_sign": "1"},
            "gauge_challenge": challenge, "sphere_panels": panels, "energy": energy_readings()}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    serialized = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        require(OUTPUT.read_text() == serialized, "Neutral cluster result differs")
        print("Verified complete-sphere contacts, collective port challenges and both energy completions")
    else:
        print(serialized, end="")
