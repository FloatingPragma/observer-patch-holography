"""Reconcile the bound-pair receiver with the registered work trials and a finite-momentum clock."""

import argparse
import base64
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from tools import strict_json
from ...receipts import matches


HERE = Path(__file__).resolve().parent
SOURCES = ("far-fronts", "near-fronts", "localized", "d2-pi", "bound-pi", "d3-pi")
KICKS = ("hold", "half-contact", "swap")
RECEIVERS = {"idle": 0, "even-exchange": 0, "detuned": 0, "current-quarter": .5, "current-full": 1}
N = 8192
ROUTE_LENGTHS = (18, 24, 30)
COLUMNS = ("primary_adjacent_before", "primary_adjacent_after", "before_bound", "before_reactive",
           "bound_return", "reactive_return", "storage_high", "secondary_receiver_high",
           "low_outside_bound", "low_bound", "high_outside_bound", "high_bound", "initial_seam_sum", "final_seam_sum")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def route_check(data):
    """Verify every internal edge against OPH, and external edges against the archived slot book."""
    routes = data["routes"]
    require(len(routes) == 18, "Incomplete material route survey")
    rings = [(r["board"], r["fixture"]) for r in routes if r["length"] == 18]
    require(len(set(rings)) == 6 and
            [(r["board"], r["fixture"], r["length"]) for r in routes] ==
            [(b, f, n) for b, f in rings for n in ROUTE_LENGTHS], "Incomplete route menu")
    seams = set(CELL_SEAMS)
    for r in routes:
        sites = r["sites"]
        require(r["length"] == len(sites) == len({(s,p) for s,p,_ in sites}), "Repeated port on ring")
        links = []
        for (s,p,k), (t,q,l) in zip(sites, sites[1:] + sites[:1], strict=True):
            if s == t:
                require(tuple(sorted((p,q))) in seams, "Absent internal material seam")
            else:
                require(k in range(3) and l in range(3), "External seam lacks a physical slot")
                links.append([s,k,t,l])
        require(len(links) == 6 and links == data["fixture_gateways"][str(r["fixture"])],
                "Different external gateways")
    return rings


def read(data):
    rings = route_check(data)
    require(data["shots"] == N and tuple(data["count_columns"]) == COLUMNS, "Different counter layout")
    counts = np.frombuffer(base64.b64decode(data["counts_u16le_base64"], validate=True), dtype="<u2")
    menu = list(product(rings, SOURCES, (2,4,7), KICKS, RECEIVERS, (0,1)))
    require(data["settings"] == len(menu) and counts.size == len(menu)*len(COLUMNS), "Truncated work census")
    digest = sha256()
    result = {}
    for ((board,fixture),source,time,kick,receiver,stored), row in zip(menu, counts.reshape(-1,len(COLUMNS)), strict=True):
        trial = f"{board}-{fixture}-capture-{source}-{time}-{kick}-{receiver}-{stored}"
        digest.update((trial + "\n").encode())
        require(np.all(row[:12] <= N) and row[8:12].sum() == N, "Invalid individual or joint counts")
        result[trial] = ((board,fixture,source,time,kick,receiver,stored), row.astype(np.int64))
    require(digest.hexdigest() == data["menu_sha256"], "Capture settings in wrong order")
    return result


def joint_law(bound, reactive, coupling, stored):
    """Blank or paid weight, each split into outside-bound and bound."""
    if stored:
        return (coupling*bound, 0., 1-bound, (1-coupling)*bound)
    return (1-bound-coupling*reactive, bound, 0., coupling*reactive)


def census(rows):
    # Ten pointer proportions and the independently summed energy balance
    # per trial. A union bound over the complete menu does not require the
    # four cells of the joint detector to be independent of each other.
    radius = sqrt(log(2*11*len(rows)/.01)/(2*N))
    by_receiver = defaultdict(lambda: [0]*5)
    pure = defaultdict(lambda: [0]*7)
    max_joint_error = max_weight_error = max_projector_error = max_balance_error = 0.
    for (board, fixture, source, time, kick, receiver, stored), row in rows.values():
        b, d = row[2:4]/N
        joint = row[8:12]
        coupling = RECEIVERS[receiver]
        predicted = joint_law(b, d, coupling, stored)
        err = max(abs(joint/N - predicted))
        require(err <= (2 + coupling)*radius, "Independent source projectors disagree with joint work")
        max_joint_error = max(max_joint_error, err)
        high = sum(predicted[2:])
        err = max(abs(row[6:8]/N - high))
        require(err <= (1 + coupling)*radius, "Different downstream work rate")
        max_weight_error = max(max_weight_error, err)
        # A transfer exchanges D with B. The donor retains (1-u) of its
        # initial population; the other projector gains u times the donor.
        donor, recipient = (b, d) if stored else (d, b)
        bound_read, reactive_read = row[4:6]/N
        donor_read, recipient_read = (bound_read, reactive_read) if stored else (reactive_read, bound_read)
        donor_error = abs(donor_read - (1-coupling)*donor)
        recipient_error = abs(recipient_read - (recipient+coupling*donor))
        require(donor_error <= (2-coupling)*radius and recipient_error <= (2+coupling)*radius,
                "Outgoing stock projectors disagree with the capture or release")
        max_projector_error = max(max_projector_error, donor_error, recipient_error)
        gap = 1.5 if receiver == "detuned" else 1.
        residual = (row[12]-row[13])/N - gap*(row[6]/N - stored)
        require(abs(residual) <= radius*sqrt(36+gap**2), "Independent seam and weight energies disagree")
        max_balance_error = max(max_balance_error, abs(residual))
        changed = sum(joint[:2] if stored else joint[2:])
        forbidden = joint[1] if stored else joint[2]
        require(forbidden == 0, "Changed weight paired with a forbidden terminal bound reading")
        if coupling == 0:
            require(changed == 0 and np.all(row[6:8] == N*stored), "Inactive receiver changed the work register")
        group = by_receiver[(receiver, stored)]
        for i, v in enumerate((1, N, changed, row[6], row[7])):
            group[i] += int(v)
        if source.endswith("-pi") and kick == "hold" and receiver == "current-full":
            group = pure[(source, stored)]
            for i, v in enumerate((1, N, changed, row[0], row[2], row[3], row[12])):
                group[i] += int(v)
    return {"settings": len(rows), "joint_exposures": len(rows)*N,
            "simultaneous_bernoulli_radius": round(radius, 9),
            "max_joint_cell_discrepancy": round(max_joint_error, 9),
            "max_independent_weight_discrepancy": round(max_weight_error, 9),
            "max_independent_projector_discrepancy": round(max_projector_error, 9),
            "max_independent_energy_residual": round(max_balance_error, 9),
            "forbidden_joint_events": 0,
            "receiver_columns": ["receiver", "initial_weight", "settings", "joint_exposures",
                                 "weight_changed_joint", "storage_high", "secondary_receiver_high"],
            "receiver_totals": [[*k,*v] for k,v in sorted(by_receiver.items())],
            "pure_hold_full_columns": ["source", "initial_weight", "settings", "joint_exposures", "weight_changed_joint",
                                       "initial_adjacent", "initial_bound", "initial_reactive", "initial_seam_hits"],
            "pure_hold_full": [[*k,*v] for k,v in sorted(pure.items())]}


def operators(n):
    """Two distinct down ports, half the swap Laplacian, and collective translation by 18 ports."""
    states = list(combinations(range(n), 2))
    index = {x:i for i,x in enumerate(states)}
    h = np.zeros((len(states),len(states)))
    shift = np.zeros_like(h)
    for j,(a,b) in enumerate(states):
        shift[index[tuple(sorted(((a+18)%n,(b+18)%n)))],j] = 1
        for moving,other in ((a,b),(b,a)):
            for neighbor in ((moving-1)%n,(moving+1)%n):
                if neighbor != other:
                    h[j,j] += .5
                    h[index[tuple(sorted((neighbor,other)))],j] -= .5
    return h, np.eye(len(states))-(shift + shift.T)/2, index


def separation(n, mode, distance, index):
    state = np.zeros(len(index), dtype=complex)
    for j in range(n):
        state[index[tuple(sorted((j,(j+distance)%n)))]] = np.exp(2j*pi*mode*j/n)/sqrt(n)
    return state


def interference(data):
    h18, perturb18, index18 = operators(18)
    require(h18.shape == (153,153) and not np.any(perturb18), "Alternate changes the captured material ring")
    for d, e in ((1,1),(2,2),(3,2)):
        state = separation(18,9,d,index18)
        require(np.linalg.norm(h18 @ state - e*state) < 1e-12, "Wrong energy on a capture source")
    n = 24
    h, shift, index = operators(n)
    vectors = [separation(n, m, 1, index) for m in (12,6)]
    pi_state, finite = vectors
    require(np.max(abs(h @ pi_state - pi_state)) < 1e-12 and
            np.max(abs(shift @ pi_state)) < 1e-12 and np.max(abs(shift @ finite - 2*finite)) < 1e-12,
            "Incorrect translation-sector challenge")
    variance = np.linalg.norm(h @ finite - finite)**2
    require(abs(variance-.5) < 1e-12, "Unexpected adjacent-word energy spread")
    pairs = data["finite_q_native"]
    require([(r["length"],r["mode"],r["time"]) for r in pairs] == [(24,12,1),(24,6,1)], "Wrong clock sectors")
    amplitudes = [complex(*r["return_amplitude"]) for r in pairs]
    laws = []
    for i, generator in enumerate((h, h + pi/2*shift)):
        energy, modes = np.linalg.eigh(generator)
        z, w = [np.dot(abs(modes.T @ v)**2, np.exp(-1j*energy)) for v in vectors]
        require(abs(z - amplitudes[0]) < 1e-12 and abs(w - (-1)**i*amplitudes[1]) < 1e-12,
                "Native mode returns disagree with the two-stock interference calculation")
        bright, dark = abs(z+w)**2/4, abs(z-w)**2/4
        laws.append([bright,dark,1-bright-dark])
    require(np.allclose(laws[0], [laws[1][1],laws[1][0],laws[1][2]], atol=1e-12, rtol=0) and
            laws[0][0]-laws[0][1] >= 1-variance/2-1e-12, "Failed finite-momentum discrimination")
    incoherent = sum(abs(a)**2 for a in amplitudes)/4
    comparisons = []
    for route in data["routes"]:
        if route["length"] != n:
            continue
        readouts = []
        for i, law in enumerate(laws):
            seed = np.random.SeedSequence([20261202, route["fixture"], i])
            uniform = np.random.Generator(np.random.PCG64(seed)).random(4096)
            readouts.append(np.bincount(np.searchsorted(np.cumsum(law)[:2], uniform), minlength=3).tolist())
        comparisons.append({"board":route["board"], "fixture":route["fixture"],
                            "native":readouts[0], "alternative":readouts[1]})
    return {"length": n, "modes": [12,6], "exposure": 1, "alternative_lambda": "pi/2",
            "adjacent_q_energy_variance": round(float(variance), 12), "outcome_order": ["bright","dark","outside"],
            "native_born": np.round(laws[0],12).tolist(), "alternative_born": np.round(laws[1],12).tolist(),
            "dephased_born_both_generators": np.round([incoherent,incoherent,1-2*incoherent],12).tolist(),
            "replicas_per_arm_per_fixture":4096, "seeded_coherent_readers":comparisons}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--verify", action="store_true")
    group.add_argument("--trial", metavar="COLLIDER_ID", help="Read the projected integer counts for a booked trial")
    args = parser.parse_args()
    raw = (HERE / "capture-observations.json").read_text(encoding="utf-8")
    digest = sha256(raw.encode()).hexdigest()
    if args.trial is not None:
        require(strict_json.load(HERE / "capture.json")["observations_sha256"] == digest,
                "Capture deposit differs from its registered digest")
    data = strict_json.loads(raw)
    rows = read(data)
    if args.trial is not None:
        if args.trial not in rows:
            parser.error("Unknown collider trial")
        print(json.dumps(dict(zip(COLUMNS, map(int, rows[args.trial][1]), strict=True)), indent=2))
        return
    result = {"observations_sha256": digest, "capture": census(rows),
              "coherent_challenge": interference(data)}
    if args.verify:
        require(matches(HERE / "capture.json", result), "Different capture receipt")
        print("Verified 3,240 work trials and the finite-momentum interference contrast")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
