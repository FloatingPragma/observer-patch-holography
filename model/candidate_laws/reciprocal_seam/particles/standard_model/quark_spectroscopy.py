"""Read energies of colour-singlet assemblies containing two registered quark candidate charges."""


import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import archive_data

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from .composite_inertia import reordering

HERE = Path(__file__).resolve().parent
OUT = HERE / "quark-spectroscopy.json"
SHOTS = 2**27
SEED = 20261203081
ARMS = {
    "vacuum": (0, ()),
    "one_spectator": (1, ()),
    "up_singlet": (3, ()),
    "up_doublet": (3, (3,)),
    "down_doublet": (3, (4,)),
    "down_singlet": (3, (3, 4)),
}


def apparatus():
    raw = (archive_data() / "compact-cells.json").read_bytes()
    recoil = json.loads((archive_data() / "birth-vacancy-recoil.json").read_bytes())
    assert sha256(raw).hexdigest() == recoil["release_geometry_sha256"]
    (case,) = [
        c
        for c in json.loads(raw)["cases"]
        if c["id"] == recoil["fixture"] == 4293383343
    ]
    inlet = case["partner"]["gateway"]
    cycle = recoil["custody"]["cycle"]
    edges = {frozenset(edge) for edge in CELL_SEAMS}
    assert sorted(cycle) == list(range(12)) and KAPPA == recoil["kappa"] == 8
    assert all(frozenset(edge) in edges for edge in zip(cycle, cycle[1:] + cycle[:1]))
    start = cycle.index(inlet)
    cycle = cycle[start:] + cycle[:start]
    assert case["formation"]["partner_offset"] == 1431127797 and inlet == 3
    return case["formation"], cycle, recoil["release_geometry_sha256"]


def transformed(state, mapping):
    moved = [tuple(mapping[x] for x in subset) for subset in state]
    phase = reordering(moved[0], True) * reordering(moved[1], True)
    return tuple(tuple(sorted(subset)) for subset in moved), phase


def sector(length, ncolour, nweak):
    ports = tuple(range(length))
    states = [
        (cs, ws)
        for cs in combinations(ports, ncolour)
        for ws in combinations([x for x in ports if x not in cs], nweak)
    ]
    at = {s: i for i, s in enumerate(states)}
    # On each active link H = (I-SWAP)/2 + kappa * occupied/vacant disagreement.
    rows, cols, data = [], [], []
    boundaries = np.zeros(len(states), dtype=int)
    for left in ports:
        right = (left + 1) % length
        mapping = list(ports)
        mapping[left], mapping[right] = right, left
        for i, state in enumerate(states):
            dest, phase = transformed(state, mapping)
            rows.append(at[dest])
            cols.append(i)
            data.append(-phase)
            occupied = set(state[0] + state[1])
            boundaries[i] += (left in occupied) != (right in occupied)
    sizes = len(states)
    rows.extend(range(sizes))
    cols.extend(range(sizes))
    data.extend([length] * sizes)
    twice_odd = coo_matrix((data, (rows, cols)), shape=(sizes, sizes)).tocsr()
    twice_h = twice_odd.copy()
    twice_h.setdiag(twice_h.diagonal() + 2 * KAPPA * boundaries)
    assert (twice_h - twice_h.T).nnz == 0

    # Translation shifts both determinants; the weak pair acquires its sign at the cyclic cut.
    index, amplitudes, seen = [], [], set()
    shift = tuple((x + 1) % length for x in ports)
    for state in states:
        if state in seen:
            continue
        pos, phase, orbit = state, 1, []
        while pos not in seen:
            seen.add(pos)
            orbit.append((at[pos], phase))
            pos, sign = transformed(pos, shift)
            phase *= sign
        assert pos == state
        if phase == 1:
            index.append([i for i, _ in orbit])
            amplitudes.extend([s / sqrt(len(orbit)) for _, s in orbit])
    lift = coo_matrix(
        (
            amplitudes,
            (
                [i for group in index for i in group],
                [j for j, group in enumerate(index) for _ in group],
            ),
        ),
        shape=(sizes, len(index)),
    ).tocsr()
    reduced = (lift.T @ twice_h @ lift).tocsr()
    if len(index) <= 2:
        energies, modes = np.linalg.eigh(reduced.toarray())
    else:
        energies, modes = eigsh(
            reduced,
            k=2,
            which="SA",
            tol=1e-13,
            v0=np.random.default_rng(81).normal(size=len(index)),
        )
    order = np.argsort(energies)
    line = float(energies[order[0]] / 2)
    wave = lift @ modes[:, order[0]]
    assert np.linalg.norm(twice_h @ wave / 2 - line * wave) < 1e-9
    if len(order) > 1:
        assert energies[order[1]] - energies[order[0]] > 1e-6
    seed = (tuple(range(ncolour)), tuple(range(ncolour, ncolour + nweak)))
    p_boundary = float(wave**2 @ boundaries) / length
    p_odd = float(wave @ (twice_odd @ wave)) / (2 * length)
    assert abs(length * (KAPPA * p_boundary + p_odd) - line) < 1e-9
    assert -1e-10 <= p_odd <= 1
    return {
        "K0_line": round(line, 9),
        "K0_dimension": len(index),
        "seed_to_filtered_mode_probability": round(float(wave[at[seed]] ** 2), 10),
    }, np.clip([p_boundary, p_odd], 0, 1)


def run():
    formation, cycle, digest = apparatus()
    length = len(cycle)
    chart = json.loads((HERE / "quark-channels.json").read_bytes())
    (panel,) = [p for p in chart["fixtures"] if p["birth"] == formation]
    readings = {tuple(x["occupied_labels"]): x for x in panel["fillings"]}
    # Bound all twelve binary readings simultaneously (two per each of six preparations).
    mean_error = sqrt(log(2 * 2 * len(ARMS) / 0.01) / (2 * SHOTS))
    radius = length * (KAPPA + 1) * mean_error
    rng = np.random.default_rng(SEED)
    cache, panels = {}, {}
    for arm, (ncolour, weak_labels) in ARMS.items():
        key = ncolour, len(weak_labels)
        if key not in cache:
            cache[key] = sector(length, *key)
        line, rates = cache[key]
        # These detector copies begin after the recorded seed-to-mode projection.
        counts = rng.binomial(SHOTS, rates)
        est = length * (KAPPA * int(counts[0]) + int(counts[1])) / SHOTS
        assert abs(est - line["K0_line"]) < radius
        record = {
            **line,
            "weak_labels": list(weak_labels),
            "boundary_and_odd_clicks": counts.tolist(),
            "energy_estimate": round(est, 7),
        }
        if ncolour == 3:
            # Include every member of each colour representation in the source chart.
            for n, triality in ((2, 2), (1, 1)):
                fillings = [
                    readings[(*cs, *weak_labels)] for cs in combinations(range(3), n)
                ]
                assert all(f["native_colour_triality"] == triality for f in fillings)
                assert all(
                    abs(f["measured_C2_from_swaps"] - 4 / 3) < 1e-7 for f in fillings
                )
                charges = {f["charge_expected"] for f in fillings}
                assert len(charges) == 1
                key = (
                    "candidate_chart_charge_in_e"
                    if n == 2
                    else "one_colour_candidate_with_pair_spectator_charge_in_e"
                )
                record[key] = charges.pop()
            record["whole_charge_in_e"] = 1 - int(4 in weak_labels)
        panels[arm] = record
    assert panels["one_spectator"]["K0_line"] == 16 and panels["vacuum"]["K0_line"] == 0
    results = {}
    for rep in ("singlet", "doublet"):
        d, u = panels["down_" + rep], panels["up_" + rep]
        est = d["energy_estimate"] - u["energy_estimate"]
        ed, eu = d["energy_estimate"], u["energy_estimate"]
        assert min(ed, eu) > radius
        results[rep] = {
            "whole_energy_ratio_down_over_up": {
                "line_ratio": round(d["K0_line"] / u["K0_line"], 9),
                "read_ratio": round(ed / eu, 9),
                "joint_99_interval": [
                    round((ed - radius) / (eu + radius), 9),
                    round((ed + radius) / (eu - radius), 9),
                ],
            },
            "down_minus_up_line": round(d["K0_line"] - u["K0_line"], 8),
            "read_difference": round(est, 7),
            "joint_99_interval": [
                round(est - 2 * radius, 7),
                round(est + 2 * radius, 7),
            ],
        }
    assert results["doublet"]["down_minus_up_line"] == 0
    assert (
        results["singlet"]["joint_99_interval"][0] > 0
        or results["singlet"]["joint_99_interval"][1] < 0
    )
    return {
        "preparation": "Fresh 12-port arrival-cell cycle. At slot 0 put the matched colour spectator, and at 1,2 the antisymmetric candidate colour pair. Couple all three into the normalized colour determinant. Put any weak stocks at successive slots from 3; two weak stocks form their own determinant. Other ports are vacant. Project onto the lowest K=0 line. Mode-selection probability is reported for the localized seed.",
        "apparatus": {
            "formation": formation,
            "compact_geometry_sha256": digest,
            "cycle_from_inlet": cycle,
            "sector": "Only these twelve ring links active. All other links held.",
            "generator": "Whole-slot swap odd projector + 8 times occupancy contrast",
            "kappa": KAPPA,
        },
        "detector": "Uniformly choose one ring edge per accepted replica. Count occupancy contrast and swap-odd on independent cohorts. Energy = 12*(8*p_boundary+p_odd), calibrated to empty reference. The reported line is the finite K=0 energy for the whole assembly.",
        "shots_per_meter": SHOTS,
        "seed": SEED,
        "simultaneous_99_energy_radius": round(radius, 8),
        "panels": panels,
        "comparison": results,
        "scope": "Prepared internal colour and charge classes on a registered geometry. A common spectator does not remove preparation-dependent binding. Flavour tags, constituent rest masses and physical unit matching are open.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(OUT.read_bytes()):
            raise ValueError("Quark spectroscopy receipt differs")
        print(
            "Verified the common-spectator singlet and doublet comparisons and the vacuum and single-stock controls."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
