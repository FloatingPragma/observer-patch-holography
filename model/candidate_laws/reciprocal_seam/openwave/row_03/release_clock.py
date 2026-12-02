"""Weak-phase comparison at birth, at a quiet write and after its inverse."""

import argparse
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ..row_04.exact_release import verify as verify_native_columns
from ...v3.thermal_probes.work.work_probe import observed

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3/runs"
ARCHIVES = {
    1: "574d16d4b8dc1f89248b13d1d0348984a85098cab3195fd626b2b6affb014fd0",
    2: "69e22fb5a43ade527d50ef049176284fe7d72ec076d74e8d7603874f1a3762e1",
}
WEAK = (WEAK_UP, WEAK_DOWN)
PAULI = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
SHOTS = 1024
SEED = 2026120303


def require(condition, message):
    if not condition:
        raise ValueError(message)


def staged_channel(background, operand, read_slot):
    """Extract the observed-slot channel at W by tracing the collar and other slot."""
    kraus = defaultdict(lambda: sp.zeros(len(LOADS), 2))
    for col, code in enumerate(WEAK):
        args = [background, background]
        args[operand] = code
        for (coin, contrast, a, b), amplitude in charged_write(*args).items():
            require(abs(contrast) < 2, "A formed single triggered the strict guard")
            ports = (a, b)
            kraus[coin, contrast, ports[1 - read_slot]][ports[read_slot], col] = amplitude
    # Off-diagonal input tests coherence independently of the populations.
    basis = sp.eye(len(LOADS))
    inject = basis[:, list(WEAK)]
    coherence = sp.Matrix([[0, 1], [0, 0]])
    mapped = sum((k * coherence * k.H for k in kraus.values()), sp.zeros(len(LOADS)))
    fraction = mapped[WEAK_UP, WEAK_DOWN]
    background_projector = basis[:, background] * basis[:, background].H
    for i, j in product(range(2), repeat=2):
        unit = sp.eye(2)[:, i] * sp.eye(2)[:, j].H
        actual = sum((k * unit * k.H for k in kraus.values()), sp.zeros(len(LOADS)))
        expected = fraction * inject * unit * inject.H
        if i == j:
            expected += (1 - fraction) * background_projector
        require(actual == expected, "Quiet write changed a normalized weak component")
    return fraction


def residence_weights():
    weights = {}
    for code, load in enumerate(LOADS):
        for facing in (0, 1):
            home, peer = (staged_channel(code, facing, slot) for slot in (facing, 1 - facing))
            require(home + peer == 1, "Lost the tagged weak response")
            require(load not in weights or weights[load] == (home, peer),
                    "Readout depends on orientation or background code")
            weights[load] = home, peer
    require(weights == {0: (sp.S.Half, sp.S.Half), 1: (1, 0), 2: (sp.S.Half, sp.S.Half)},
            "Unexpected in-contact spatial response")
    return weights


def birth_density(loads):
    args = [DOUBLE if x == 2 else VACANT for x in loads]
    blocks = defaultdict(lambda: sp.zeros(4, 1))
    for (coin, contrast, a, b), amplitude in charged_write(*args).items():
        blocks[coin, contrast][2 * WEAK.index(a) + WEAK.index(b)] = amplitude
    return sum((v * v.H for v in blocks.values()), sp.zeros(4))


def cuts(level):
    path = RUNS / f"level{level}-seed2026120113.npz"
    require(sha256(path.read_bytes()).hexdigest() == ARCHIVES[level], "Changed small-sphere archive")
    with np.load(path, allow_pickle=False) as data:
        graph, rows = data["neighbors"], data["primary_rows"]
    histories = observed(lambda s: (graph[s].tolist(), rows[s]))
    candidates = []
    for a in range(len(rows)):
        for depth, b, q, p, decision in histories(a)[2]:
            if decision == 1 and a < b:
                later = sorted((d, site, peer, other) for site in (a, b)
                               for d, peer, own, other, _ in histories(site)[2] if d > depth)
                candidates.append(((a, b), depth, (q, p), later))
    if level == 1:
        # Cover the smallest archived release. Fix ties by native address.
        return min(candidates, key=lambda c: (-len(c[3]), c[0]))
    return next(c for c in candidates if c[0] == (166, 167))


def large_cuts():
    path = HERE.parent / "row_02/core-bookings.json"
    record = json.loads(path.read_text())
    expected = "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"
    require(record["run_receipt_sha256"] == expected, "Changed certified release")
    pair = record["selected_pairs"][0]
    ends = pair["endpoints"]
    later = sorted((e["rank"], site, e["peer_offset"], e["peer_load"])
                   for site, events in zip(ends, pair["later_contacts_by_endpoint"], strict=True)
                   for e in events)
    return tuple(ends), pair["formation_rank"], pair["formation_loads"], later


@cache
def tensor(loads, turns, background):
    # Model Born predictions. Detector receives only its own axis and local outcomes.
    rho = sp.eye(4) / 4 if background else birth_density(loads)
    delta = sp.kronecker_product(sp.diag(1, sp.I ** turns), sp.eye(2))
    rho = delta * rho * delta.H
    return tuple(tuple(int(sp.trace(rho * sp.kronecker_product(i, j))) for j in PAULI)
                 for i in PAULI)


def compare(level, witness, weights):
    ends, birth, loads, later = witness
    require(set(loads) == {0, 2}, "The seed needs a genuine strict birth")
    loads = tuple(loads)
    rng = np.random.default_rng(np.random.SeedSequence([SEED, level]))
    records = []

    def panel(stage, depth, site, other, peer_load, q, turns):
        arms = {}
        for label, n, background in (("ordinary", 0, False), ("driven", turns, False),
                                     ("independent_weak", 0, True)):
            matrix = tensor(loads, n, background)
            histograms = []
            for i in (0, 1):  # X/X then Y/X, keeping every pair of detector outcomes
                r = matrix[i][0]
                probabilities = np.zeros((3, 3))
                for ai, sa in ((0, -1), (2, 1)):
                    for bi, sb in ((0, -1), (2, 1)):
                        probabilities[ai, bi] = float(q * (1 + sa * sb * r) / 4)
                # At a 1:0 or 1:2 write the background at the home site is
                # outside weak. Its distant partner has two equiprobable signs.
                if q != 1:
                    if site == ends[0]:
                        probabilities[1, [0, 2]] = float(1-q)/2
                    else:
                        probabilities[[0, 2], 1] = float(1-q)/2
                require(np.all(probabilities >= 0) and probabilities.sum() == 1, "Incomplete readout")
                histograms.append(rng.multinomial(SHOTS, probabilities.ravel()).reshape(3, 3).tolist())
            arms[label] = {"conditional_tensor_ABC_order_XYZ": matrix,
                           "two_quadratures_including_outside": [str(-q * matrix[i][0]) for i in (0, 1)],
                           "XX_YX_signed_histograms": histograms}
        records.append({"cut": stage, "dependency_rank": depth, "serviced_endpoint": site,
                        "service_peer": other, "incoming_peer_load": peer_load,
                        "both_weak_probability": str(q), "planted_quarter_turns": turns,
                        "arms": arms})

    turns = 0
    panel("birth", birth, None, None, None, sp.S.One, turns)
    for depth, site, other, peer_load in later:
        panel("at_write", depth, site, other, peer_load, weights[peer_load][0], turns)
        turns += int(site == ends[0])
        panel("after_service", depth, site, other, peer_load, sp.S.One, turns)
    require(all(p["arms"]["ordinary"]["two_quadratures_including_outside"] == ["1", "0"]
                for p in records if p["cut"] != "at_write"), "Native release phase drifted")
    return {"level": level, "pair_addresses_or_core_offsets": ends, "birth_loads": loads,
            "records": records}


def run():
    verify_native_columns()
    weights = residence_weights()
    profiles = [compare(n, cuts(n), weights) for n in (1, 2)]
    profiles.append(compare(202, large_cuts(), weights))
    longest = profiles[1]["records"]
    require([p["incoming_peer_load"] for p in longest if p["cut"] == "at_write"] == [0, 2, 1, 1],
            "Level 2 contact sequence changed")
    require(longest[2]["arms"]["driven"]["two_quadratures_including_outside"] == ["0", "1"] and
            longest[4]["arms"]["driven"]["two_quadratures_including_outside"] == ["-1", "0"],
            "Quarter-turn control escaped the meter")
    return {"law": "Reciprocal Seam 20261201-versioned-v3", "material_seed_levels_1_and_2": 2026120113,
            "small_archive_sha256": ARCHIVES,
            "level202_bookings_sha256": sha256((HERE.parent / "row_02/core-bookings.json").read_bytes()).hexdigest(),
            "shots_per_setting": SHOTS, "readout_seed": SEED,
            "histogram_outcomes_each_site": ["minus", "outside weak", "plus"],
            "histogram_axes": ["X at first endpoint, X at second", "Y at first endpoint, X at second"],
            "staged_code_weight_home_then_peer_by_neighbour_load":
                {k: [str(v) for v in val] for k, val in weights.items()},
            "profiles": profiles}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    material = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        require(material == (HERE / "release-clock.json").read_text(), "Release-clock receipt differs")
        print("Verified stage and release weak-phase panels, positive rotation and background controls.")
    else:
        print(material, end="")
