"""Replay the registered work transducer on one shared seam of the four entropy preparations."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ..row_02.common_port import strict_components
from ..row_02.herald import require
from ..row_02.tagged_energy import transducer
from ...thermal_probes.work.work_probe import INITIAL_WEIGHT, instrument, observed, trial
from .overlap_meter import CORRELATED, FAIR, INPUT, audit, mean


HERE = Path(__file__).resolve().parent
RESULT = HERE / "connected-work.json"


def mixed(values):
    """Any statistic of this pair separates the portfolios iff this multiset differs."""
    return Counter([values[0], values[3]]) != Counter([values[1], values[2]])


def local_weak_read(history, owner):
    initial, terminal, records = history(owner)
    if terminal == 0:
        return None, None
    born = [e for e in records if e[4]]
    require(len(born) == 1 and initial in (0, 2), "Single does not come from one strict birth")
    _, peer, own, other, _ = born[0]
    ordering = [DOUBLE if q == 2 else VACANT for q in (own, other)]
    rho = sum((v*v.H for v in strict_components(*ordering).values()), sp.zeros(4))
    marginal = sp.Matrix(2, 2, lambda i, j: sum(rho[2*i+k, 2*j+k] for k in range(2)))
    require(marginal == sp.eye(2)/2, "Native strict marginal changed")
    return peer, marginal


def run():
    survey = audit()
    with np.load(INPUT, allow_pickle=False) as data:
        rows = data["rows"].copy()
        graph = data["graph"].tolist()
    histories = [observed(lambda site, row=row: (graph[site], row[site])) for row in rows]
    candidates = []
    total_wires, always_enrolled = 0, 0
    for first, peers in enumerate(graph):
        for second in peers:
            if first >= second:
                continue
            total_wires += 1
            readings, contact_readings = [], []
            for history in histories:
                e = next((e for e in history(first)[2] if e[1] == second), None)
                readings.append((history(first)[1], history(second)[1]) if e else None)
                contact_readings.append((e[2], e[3], e[4]) if e else None)
            always_enrolled += all(r is not None for r in readings)
            if mixed(readings):
                candidates.append(((first, second), readings, contact_readings))
    require(len(candidates) == 1, "The declared exhaustive selection is ambiguous")
    seam, readings, contacts = candidates[0]
    require(readings == [(0,0), (1,0), (0,1), (1,1)] and contacts == [(*r, 0) for r in readings],
            "The shared quiet contact fails to confirm the terminal values")
    gate, complete, empty = transducer()
    require(gate**2 == sp.eye(9), "Inverse cycle fails")
    plus, minus = [sp.Matrix([1, s])/sp.sqrt(2) for s in (1, -1)]
    cost, probabilities, control_cost, birth_peers = [], [], [], []
    passive_site, passive_bond = [], []
    for row_index, (history, loads) in enumerate(zip(histories, readings, strict=True)):
        energy = instrument(history, list(seam))
        passive_site.append(F(energy(loads, "site"), 2))
        passive_bond.append(F(energy(loads, "bond"), 2))
        material = [local_weak_read(history, site) for site in seam]
        birth_peers.append([peer for peer, _ in material])
        # The declared transposition fixes other sectors. The weight stays at
        # its input on them. A common charged collar is supplied on each copy.
        probability, sham = F(0), F(0)
        if loads == (1, 1):
            require(len(set((*seam, *birth_peers[row_index]))) == 4, "Birth partners overlap")
            joint = sp.kronecker_product(*(rho for _, rho in material))
            for collar in (plus, minus):
                rho = sp.diag(sp.zeros(1), sp.kronecker_product(collar*collar.H, joint))
                final = gate*rho*gate.H
                require(sp.trace(final) == 1 and gate*final*gate.H == rho, "Inverse fails on inputs")
                value = F((empty.H*final*empty)[0])
                if collar == plus:
                    probability = value
                else:
                    sham = value
            stroke = trial(loads, ["repair"], energy, "site")
            require(stroke["weight_half_units"] == [INITIAL_WEIGHT, 0], "Failed to weigh reverse stroke")
        probabilities.append(probability)
        cost.append(probability)
        control_cost.append(sham)
    # Ordinary calibration on the same two sites in the same frozen environment.
    forward = trial((0, 2), ["repair"], instrument(histories[-1], list(seam)), "site", initial=0)
    require(gate*empty == complete and forward["secondary_load_excited"] == 1 and
            forward["weight_half_units"] == [0, 2], "Independent secondary pointer failed")
    require(probabilities == [0, 0, 0, F(1,4)] and not any(control_cost),
            "Expected two independently formed halves and a null collar control")

    def summarize(values):
        fair, correlated = mean(values, FAIR), mean(values, CORRELATED)
        return {"values_00_01_10_11": [str(x) for x in values], "independent_mean": str(fair),
                "three_quarters_mean": str(correlated), "difference": str(correlated-fair)}

    require(summarize(cost)["difference"] == "1/32", "Connected cost changed")
    return {"law": "Reciprocal Seam v3", "level": 1, "observers": 80,
            "native_receipt_sha256": survey["input_sha256"], "source_word_reader": survey["source_word_reader"],
            "source_words": survey["source_word_order"], "candidate_seams": [list(seam)],
            "physical_wires_checked": total_wires, "always_enrolled_seams": always_enrolled,
            "paired_native_terminal_loads": readings, "corroborating_quiet_contact_readings": contacts,
            "native_strict_birth_peers": birth_peers,
            "protocol": "Fresh matched copies at primary release. Apply the previously registered coherent-collar inverse once to the actual two local stocks. The declared gate is identity outside its exchange subspace. Preserve both work outcomes. Repeat with the orthogonal collar. The forward control delivers a full gap to a second work load.",
            "reverse_stroke_cost_in_apparatus_gaps": summarize(cost),
            "orthogonal_collar_cost_in_gaps": summarize(control_cost),
            "undriven_site_assignment_in_gaps": summarize(passive_site),
            "undriven_incident_bond_assignment_in_gaps": summarize(passive_bond),
            "ordinary_forward_control_secondary_load": forward["secondary_load_excited"],
            "unread_forward_then_inverse": "identity", "probabilities": "Exact finite Born expectations.",
            "inference": "Correlation changes the work an added joint comparison takes from its prepared weight. Neither this cost nor the preparation-weighted response is an independently identified equilibrium stress."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        require(out == RESULT.read_text(), "Connected work result differs")
        print("Verified the unique shared seam, nonzero driven-work difference and passive controls")
    else:
        print(out, end="")
