"""Read every neutral formation on the electric pilot and test its subsequent contacts."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term


HERE = Path(__file__).resolve().parent
CLI = HERE.parents[4].parent / "large-defect-collider/target/release/lss"
CANDIDATE = "161baf823dbdb809627b254cf5c2020964460dc2"
VACANT, UPPER, LOWER, DOUBLE = 0, 4, 5, 6
HASHES = {
    "neighbors": "26f473c938ff4482be650982c1ab576f79e2aa729691a9df73f52d441c32627a",
    "reverse": "0e318079ddcc03b7ab86ed8984f6ed713c98a806fdf9d8253e4a66e4b835dc18",
    "material": "a3f989aa83af6d3b13746c03f96d9c7421e86f4aa4d6a9a3a2c713e5d7967976",
    "electric": "9280cfcdaaa5ab654f365e88a8881784b8e8275cfcd64974fa893d3a3b7e419c",
}


def scan_sphere(arrays):
    material, electric = arrays["material"], arrays["electric"]
    graph, reverse = arrays["neighbors"], arrays["reverse"]
    for name, expected in HASHES.items():
        assert sha256(arrays[name].tobytes()).hexdigest() == expected, name
    counts = Counter()
    booked_vacancies = []
    for donor, row in enumerate(material):
        for slot, raw in enumerate(row[4:7]):
            if raw >> 4 != 1 or raw & 3 != 2:
                continue
            vacancy = int(graph[donor, slot])
            back = int(reverse[donor, slot])
            assert graph[vacancy, back] == donor and reverse[vacancy, back] == slot
            assert raw == 18 and material[vacancy, 4 + back] == 24
            assert tuple(material[[donor, vacancy], 0]) == (2, 0)
            assert tuple(material[[donor, vacancy], 1]) == (1, 1)
            initial = electric[[donor, vacancy], 5].astype(int)
            final = electric[[donor, vacancy], 6].astype(int)
            assert initial.tolist() == [-3, 0] and sorted(final.tolist()) == [-3, 0]
            assert (final - initial).tolist() == [electric[donor, slot], electric[vacancy, back]]
            counts["births"] += 1
            neutral = donor if final[0] == 0 else vacancy
            counts["neutral_at_former_" + ("double" if neutral == donor else "vacancy")] += 1
            hand = material[neutral, 8:14].view("<u2")
            birth_order = hand[slot if neutral == donor else back]
            for later in np.flatnonzero(hand > birth_order):
                peer = graph[neutral, later]
                other = reverse[neutral, later]
                observed = material[neutral, 4 + later]
                assert observed >> 4 == 0 and observed & 3 == 1
                assert material[peer, 8:14].view("<u2")[other] == hand[later]
                assert electric[neutral, later] == electric[peer, other] == 0
                counts["later_quiet_services_at_neutral"] += 1
            route = int(electric[neutral, 7])
            if route < 0 or material[neutral, 22] != 1:
                continue
            receiver = int(graph[neutral, route])
            if receiver in (donor, vacancy) or material[receiver, 1] != 0:
                continue
            opposite = int(reverse[neutral, route])
            assert electric[receiver, 7] == opposite and material[neutral, 23] == route
            assert tuple(electric[receiver, 3:7]) == (0, 0, 0, 0)
            assert tuple(electric[neutral, 3:5]) == (0, 0)
            booked_vacancies.append([donor, vacancy, neutral, receiver])
    return {"level": 2, "owners": len(material), "preparation_seed": 2026120113,
            "electric_shot": 0, "counts": dict(counts),
            "neutral_booked_to_third_settled_vacancy": booked_vacancies, "raw_sha256": HASHES}


def read_ldc(cli, operation, left, right, field):
    output = subprocess.check_output(
        [str(cli), operation, str(left), str(right), str(field)], text=True)
    result = [json.loads(line) for line in output.splitlines()]
    assert all(term["candidate"] == CANDIDATE for term in result)
    return result


def populations(left, right):
    return (int(left in (UPPER, DOUBLE)) + int(right in (UPPER, DOUBLE)),
            int(left in (LOWER, DOUBLE)) + int(right in (LOWER, DOUBLE)))


def witnessed_route_controls(cli):
    """Compose two distinct seams with a fresh vacant third receiver."""
    outcomes = {}
    for arm, birth_op, next_op in (("ordinary", "repair", "repair"),
                                   ("booked_exit", "repair", "exchange"),
                                   ("no_birth_booked_exit", "withhold", "exchange")):
        distribution = Counter()
        for birth in read_ldc(cli, birth_op, DOUBLE, VACANT, 0):
            for flight in read_ldc(cli, next_op, birth["output"][0], VACANT, 0):
                code = flight["output"][1]
                load = 0 if code == VACANT else 2 if code == DOUBLE else 1
                recorded = (load, CHARGE_THIRDS[code], -flight["outward_change_thirds"])
                # Coin, material and flux distinguish the deposited sharp terms.
                amplitude = Fraction(birth["amplitude_halves"] * flight["amplitude_halves"], 4)
                distribution[recorded] += amplitude**2
        assert sum(distribution.values()) == 1
        outcomes[arm] = distribution
    assert outcomes["ordinary"] == {(0, 0, 0): 1}
    assert outcomes["booked_exit"] == {(1, 0, 0): Fraction(1, 2), (1, -3, -3): Fraction(1, 2)}
    assert outcomes["no_birth_booked_exit"] == {(2, -3, -3): 1}
    return {arm: [{"load": load, "charge_thirds": charge, "outward_change_thirds": shift,
                   "probability": str(probability)} for (load, charge, shift), probability in sorted(table.items())]
            for arm, table in outcomes.items()}


def compare_operations(cli):
    # Keep incoming flux arbitrary in the proof. A nonzero calibrated value
    # tests pointer signs and changes in the independent runtime comparison.
    field = 7
    touching_upper = 0
    for left, right in product(range(7), repeat=2):
        for op in ("repair", "exchange"):
            rust = read_ldc(cli, op, left, right, field)
            rer = repair_terms(left, right, field) if op == "repair" else (swap_term(left, right, field),)
            assert len(rust) == len(rer)
            for read, term in zip(rust, rer, strict=True):
                a, b = read["output"]
                assert (a, b) == (term.left, term.right)
                assert term.amplitude == Fraction(int(read["amplitude_halves"]), 2)
                assert (read["coin"], read["collar"]) == (term.collar or (None, None))
                assert read["outward_flux_thirds"] == [int(term.flux), -int(term.flux)]
                assert populations(a, b) == populations(left, right)
                assert sum(CHARGE_THIRDS[s] for s in (a, b)) == CHARGE_THIRDS[left] + CHARGE_THIRDS[right]
            if op == "repair" and UPPER in (left, right):
                read, = rust
                assert read["output"] == [left, right] and read["amplitude_halves"] == 2
                assert read["outward_change_thirds"] == 0
                touching_upper += 1
    arms = {}
    for name, op, left in (("booked_neutral", "exchange", UPPER), ("ordinary_neutral", "repair", UPPER),
                           ("booked_blank", "exchange", VACANT), ("booked_charged", "exchange", LOWER)):
        read, = read_ldc(cli, op, left, VACANT, field)
        receiver = read["output"][1]
        arms[name] = {"receiver_occupied": receiver != VACANT, "receiver_charge_thirds": CHARGE_THIRDS[receiver],
                      "receiver_outward_flux_change_thirds": -read["outward_change_thirds"]}
    assert arms["booked_neutral"] == {"receiver_occupied": True, "receiver_charge_thirds": 0,
                                      "receiver_outward_flux_change_thirds": 0}
    assert arms["ordinary_neutral"] == arms["booked_blank"]
    assert arms["booked_charged"]["receiver_outward_flux_change_thirds"] == -3
    return {"native_input_columns_per_operation": 49, "quiet_columns_touching_upper": touching_upper,
            "receiver_comparisons": arms}


def authenticate_historical_route(material_dir):
    # Use historical records exclusively to identify a concrete witnessed
    # wiring. The receiver in the fresh comparison is prepared vacant.
    release = json.loads((HERE / "witnessed-pairs.json").read_bytes())[1]
    witness = release["witnesses"]["0"]
    for name, expected in release["hashes"].items():
        with (material_dir / name).open("rb") as stream:
            assert file_digest(stream, "sha256").hexdigest() == expected, name
    base = int(json.loads((HERE.parents[1] / "runs/level202-r3000/level202-central.json").read_bytes())
               ["key_offset_base"])
    keys = np.memmap(material_dir / "keys.u64", "<u8", "r")
    owners = [int(np.searchsorted(keys, int(key) - base))
              for key in witness["source_partner_receiver"] + witness["earlier_witnesses"]]
    assert [str(base + int(keys[i])) for i in owners] == (
        witness["source_partner_receiver"] + witness["earlier_witnesses"])
    assert all(np.memmap(material_dir / "core-mask.u8", "u1", "r")[owners])
    source, partner, receiver, first, second = owners
    rows = np.memmap(material_dir / "rows.u8", "u1", "r").reshape(-1, 48)
    graph = np.memmap(material_dir / "neighbors.u32", "<u4", "r").reshape(-1, 3)
    rev = np.memmap(material_dir / "reverse.u8", "u1", "r").reshape(-1, 3)
    for a, b in ((source, partner), (source, receiver), (source, first), (partner, second)):
        s, = np.flatnonzero(graph[a] == b)
        assert graph[b, rev[a, s]] == a
        rank = int(rows[a, 8:14].view("<u2")[s])
        if (a, b) == (source, partner):
            assert rank == witness["formation_contact_order"] and rows[a, 4+s] == 18
        if b in (first, second):
            assert rank == witness["earlier_contact_orders"][int(b == second)] and rows[a, 4+s] >> 4 == 0
    assert graph[source, rows[source, 23]] == receiver
    assert rows[receiver, 1] == 1
    return owners


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc-cli", type=Path, default=CLI)
    parser.add_argument("--level202", type=Path, help="authenticate the historical witnessed route")
    parser.add_argument("--regenerate", action="store_true", help="reacquire the electric Level 2 settlement")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with np.load(HERE / "flux-sphere.npz", allow_pickle=False) as deposited:
        sphere = scan_sphere(deposited)
    if args.regenerate:
        from ...coupled.native import prepared_sphere
        fresh = prepared_sphere(2, seed=2026120113, electric_shot=0)
        assert sphere == scan_sphere({"material": fresh.rows, "electric": fresh.electric,
                                      "neighbors": fresh.graph, "reverse": fresh.reverse})
    witness = json.loads((HERE / "witnessed-pairs.json").read_bytes())[1]["witnesses"]["0"]
    if args.level202:
        assert authenticate_historical_route(args.level202) == [4859072, 4859093, 4859074, 4859080, 4859094]
    result = {"candidate": CANDIDATE, "electric_release": "20261203-electric-seams-v1",
              "sphere": sphere, "level202_historical_wiring": witness,
              "fresh_collider_controls": compare_operations(args.ldc_cli),
              "level202_fresh_receiver_after_source_repair": witnessed_route_controls(args.ldc_cli)}
    if args.verify:
        assert result == json.loads((HERE / "flux-daughter.json").read_bytes())
        print("Verified electric births, free and booked receiver controls, and both population invariants.")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
