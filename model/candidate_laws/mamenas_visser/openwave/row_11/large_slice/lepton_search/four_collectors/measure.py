"""Compare prepared orbital flight, circuit interference and two-receiver energy."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import atan2, log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import measure as native
from .archive import RECEIPT


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "records.json"
SHOTS = 2**52
PHASE_SHOTS = 2**36
SEEDS = (780641, 780667)
PHASE_COMPARISONS = 52
FRINGE_COMPARISONS = 48
HOST, ORBITAL = np.eye(6)[:2]
STANDARD = np.eye(6)[3]


def pair(contact):
    return tuple(contact["orientation"])


def turn(contact):
    p, q = pair(contact)
    count = contact["clipped_negative_count"]
    expected = sum(native.operators(p, q, count, shots=8))
    actual = native.sim.rotation(p, q, count)
    np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)
    np.testing.assert_allclose(actual[:3, 3:], 0, atol=2e-12, rtol=0)
    np.testing.assert_allclose(actual[3:, :3], 0, atol=2e-12, rtol=0)
    return actual


def node(site):
    return site["core_row"], site["port"]


def prepare(route, source=True):
    initial = node(route[0]["a"])
    return {initial: Fraction(1)} if source else {}


def project(amplitudes, a, b, sign):
    x, y = amplitudes.get(a, 0), amplitudes.get(b, 0)
    terms = amplitudes.copy() if sign > 0 else {}
    terms[a] = (x + sign * y) * Fraction(1, 2)
    terms[b] = (y + sign * x) * Fraction(1, 2)
    return terms


def check_two_port_algebra(route):
    # Embed both orbitals and check the final co-rotated analyzers on the
    # actual Kraus blocks, including the port order read from the ledger.
    for contact in route:
        w = turn(contact)
        x, y = np.outer(ORBITAL, HOST), np.outer(HOST, ORBITAL)
        for sign in (1, -1):
            rotation = w if sign < 0 else np.eye(6)
            wave = x + 0.31j * y
            read = rotation @ ((wave + sign * wave.T) / 2) @ rotation.T
            for target, expected in (
                ((rotation @ ORBITAL, rotation @ HOST), (1 + 0.31j * sign) / 2),
                ((rotation @ HOST, rotation @ ORBITAL), (0.31j + sign) / 2),
            ):
                np.testing.assert_allclose(
                    np.vdot(np.outer(*target), read), expected, atol=2e-12, rtol=0
                )


def retained(route, *, cut=False, which_path=False, source=True):
    final = node(route[-1]["b"])
    cut_at = next(
        i for i, contact in enumerate(route[:-1]) if node(contact["a"])[0] != node(contact["b"])[0]
    )
    branches = [prepare(route, source)]
    for i, contact in enumerate(route[:-1]):
        if cut and i == cut_at:
            continue
        a, b = node(contact["a"]), node(contact["b"])
        branches = [project(arm, a, b, 1) for arm in branches]
        if which_path and i == 0:
            # The binary measurement resolves whether the orbital left its start
            # at the first comparison. Keep both public outcomes.
            branches = [
                {site: value for site, value in arm.items() if (site == a) == stayed}
                for arm in branches
                for stayed in (False, True)
            ]
    a, b = node(route[-1]["a"]), final
    return [
        sum(abs(project(arm, a, b, sign)[final])**2 for arm in branches)
        for sign in (1, -1)
    ]


def product_flight(route, source):
    """Ordinary endpoint channels with the recorded settings held fixed."""
    stock = {}
    for contact in route:
        w = turn(contact)
        for site in (node(contact["a"]), node(contact["b"])):
            ray = ORBITAL if source and site == node(route[0]["a"]) else HOST
            stock[site] = w @ stock.get(site, ray)
    final = node(route[-1]["b"])
    reference = np.eye(6)
    for contact in route:
        if final in (node(contact["a"]), node(contact["b"])):
            reference = turn(contact) @ reference
    probability = abs(np.vdot(reference @ ORBITAL, stock[final]))**2
    np.testing.assert_allclose(probability, 0, atol=2e-24, rtol=0)
    return Fraction(0)


def counts(probabilities, rng):
    numerators = [float(probability) for probability in probabilities]
    draws = rng.multinomial(SHOTS, numerators + [1 - sum(numerators)])
    return draws.tolist()


def counts_record(route, probabilities, rngs):
    check_two_port_algebra(route)
    return {
        "path_contact_count": len(route),
        "arrival_probabilities": {
            name: [str(value) for value in values] for name, values in probabilities.items()
        },
        "laboratories": [
            {
                name: counts(values, rng) for name, values in probabilities.items()
            }
            for rng in rngs
        ],
    }


def outward(route, rngs):
    assert node(route[0]["a"])[0] != node(route[-1]["b"])[0]
    active = retained(route)
    assert active == [Fraction(1, 4**len(route))] * 2
    arms = {
        "retained": active,
        "gateway_cut": retained(route, cut=True),
        "source_off": retained(route, source=False),
    }
    ordinary = [product_flight(route, source) for source in (True, False)]
    assert all(sum(probability) == 0 for name, probability in arms.items() if name != "retained")
    result = counts_record(route, {**arms, "ordinary_source_on_and_off": ordinary}, rngs)
    result["terminal_sector_read"] = sector_read(route[-1], rngs)
    # Each booked effect preserves the all-clear tagword. Committing the
    # two terminal tags on the very same orbital arrivals changes no count.
    result["joint_retained_orbital_arrivals_by_terminal_tagword"] = [
        [sum(lab["retained"][:2]), 0, 0, 0] for lab in result["laboratories"]
    ]
    return result


def sector_read(contact, rngs):
    """Read both terminal tags with prepared opposite-sector direction controls."""
    output = {}
    for label, x, y in (
        ("orbital_on_clear_host", ORBITAL, HOST),
        ("forward_sector_standard", STANDARD, HOST),
        ("reverse_sector_standard", HOST, STANDARD),
    ):
        sign_and_sectors = []
        wave = np.outer(x, y)
        for sign in (1, -1):
            w = turn(contact) if sign < 0 else np.eye(6)
            read = w @ ((wave + sign * wave.T) / 2) @ w.T
            sign_and_sectors.append([
                float(np.linalg.norm(read[3 * a:3 * a + 3, 3 * b:3 * b + 3])**2)
                for a, b in ((0, 0), (0, 1), (1, 0), (1, 1))
            ])
        expected = (
            [0.5, 0, 0, 0] if label == "orbital_on_clear_host" else [0, 0.25, 0.25, 0]
        )
        np.testing.assert_allclose(
            sign_and_sectors, [expected, expected], atol=2e-12, rtol=0
        )
        probabilities = expected * 2
        output[label] = {
            "complete_sign_and_sector_probability": probabilities,
            "laboratories": [rng.multinomial(SHOTS, probabilities).tolist() for rng in rngs],
        }
    return output


def circuit(route, rngs):
    assert node(route[0]["a"]) == node(route[-1]["b"])
    coherent = retained(route)
    cut = retained(route, cut=True)
    which = retained(route, which_path=True)
    assert coherent[0] > coherent[1] and cut[0] == cut[1] and which[0] == which[1]
    probabilities = {
        "coherent": coherent,
        "gateway_cut": cut,
        "which_path": which,
        "source_off": retained(route, source=False),
    }
    result = counts_record(route, probabilities, rngs)
    intervals = []
    radius = 2 * sqrt(log(2 * FRINGE_COMPARISONS / 0.01) / (2 * SHOTS))
    for lab in result["laboratories"]:
        measured = {}
        for name, (plus, minus, _) in lab.items():
            difference = (plus - minus) / SHOTS
            measured[name] = [difference - radius, difference + radius]
            assert measured[name][0] <= probabilities[name][0] - probabilities[name][1]
            assert measured[name][1] >= probabilities[name][0] - probabilities[name][1]
        assert measured["coherent"][0] > 0
        intervals.append(measured)
    result["plus_minus_joint_differences_99"] = intervals
    return result


def phase(contacts, sector, rngs):
    assert len(contacts) == 2 and contacts[0]["sweep"] < contacts[1]["sweep"]
    assert node(contacts[0]["a"]) == node(contacts[1]["a"])
    slc = slice(3 * sector, 3 * sector + 3)
    word = (turn(contacts[1]) @ turn(contacts[0]))[slc, slc]
    # A real three-dimensional rotation has phases 0, +g, -g. The
    # reference is an independent polarization analyzer on the same triplet.
    eigenvalues, eigenvectors = np.linalg.eig(word)
    order = np.argsort(np.angle(eigenvalues))
    low, high = np.zeros((2, 6), dtype=complex)
    low[slc] = eigenvectors[:, order[1]]
    high[slc] = eigenvectors[:, order[2]]
    g = float(np.angle(eigenvalues[order[2]]))
    assert 0 <= g < pi
    prep = (low + high) / sqrt(2)
    output = prep.copy()
    output[slc] = word @ prep[slc]
    labs = []
    for rng in rngs:
        raw = {
            axis: native.histogram(
                rng,
                [float(np.vdot(output, e @ output).real) for e in native.analyzers(low, high, axis)],
                PHASE_SHOTS,
            )
            for axis in ("X", "Y")
        }
        lo, hi = native.angle_read(raw, PHASE_COMPARISONS)
        lo, hi = max(0.0, lo), hi
        assert lo <= g <= hi
        labs.append({"phase_radians_99": [lo, hi], "raw": raw})
    return {"sector": sector, "radians_per_composed_exposure": g, "laboratories": labs}


def budget(parent, receivers):
    evaluations = []
    for (i, a), (j, b) in combinations(enumerate(receivers), 2):
        bounds = []
        for lab, left, right in zip(parent["laboratories"], a["laboratories"], b["laboratories"], strict=True):
            p0, p1 = lab["phase_radians_99"]
            a0, a1 = left["phase_radians_99"]
            b0, b1 = right["phase_radians_99"]
            bounds.append([a0 + b0 - 2 * p1, a1 + b1 - 2 * p0])
        evaluations.append({
            "arm_indices": [i, j],
            "two_positive_receiver_quanta_minus_maximum_parent_drop_99": bounds,
        })
    return evaluations


def run():
    data = RECEIPT.read_bytes()
    source = json.loads(data)
    donor_data = (HERE.parent / "archive-donors.json.gz").read_bytes()
    donors = {d["owner"]: d for d in json.loads(gzip.decompress(donor_data))}
    cases = []
    for case in source["cases"]:
        address = case["donor"]
        rngs = [np.random.default_rng([seed, address["core_row"]]) for seed in SEEDS]
        parent = phase(case["parent_clock"], 1, rngs)
        receivers = []
        arms = []
        for arm in case["arms"]:
            receivers.append(phase(arm["arrival_clock"], 0, rngs))
            arms.append({
                "receiver": arm["receiver"],
                "outward": outward(arm["outward"], rngs),
                "cycle": circuit(arm["cycle"], rngs) if arm["cycle"] else None,
            })
        cases.append({
            "donor": address,
            "archived_donor": donors[address["owner"]],
            "parent_clock": parent,
            "receiver_clocks": receivers,
            "energy_budgets": budget(parent, receivers),
            "arms": arms,
        })
    return {
        "archive_receipt_sha256": sha256(data).hexdigest(),
        "archived_donor_receipt_sha256": sha256(donor_data).hexdigest(),
        "seeds": SEEDS,
        "prepared_orbital_counts_per_arm": SHOTS,
        "counts_order": ["final positive and orbital", "final negative and orbital", "other"],
        "terminal_tagword_order": ["00", "01", "10", "11"],
        "prepared_Ramsey_counts_per_setting": PHASE_SHOTS,
        "scope": "matched preparations on measured archived contacts and settings",
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULTS.write_text(payload)
    elif RESULTS.read_text() != payload:
        raise ValueError("Collector measurements differ from the result receipt")
    for case in result["cases"]:
        row = case["donor"]["core_row"]
        circuit_read = next(arm["cycle"] for arm in case["arms"] if arm["cycle"])
        difference_lower_bound = min(
            lab["coherent"][0] for lab in circuit_read["plus_minus_joint_differences_99"]
        )
        deficit_lower_bound = min(
            interval[0]
            for pair in case["energy_budgets"]
            for interval in pair["two_positive_receiver_quanta_minus_maximum_parent_drop_99"]
        )
        print(row, len(case["arms"]), f"{difference_lower_bound:.6g}", f"{deficit_lower_bound:.6g}")


if __name__ == "__main__":
    main()
