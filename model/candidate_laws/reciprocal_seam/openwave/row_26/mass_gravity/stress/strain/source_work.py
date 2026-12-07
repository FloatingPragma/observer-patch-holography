"""Read the full matched material work while changing the dimer's spectator load contacts."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from .. import park
from ..balance import INPUT, JOINT_SHA, TRANSFER_SHA, pinned
from ....guard_reconstruction import reservoir, sphere_transfer as st

HERE = Path(__file__).resolve().parent


def observe(at, source, stations, arm):
    guard = source["roles"][2]
    left, right = stations["dimer"]
    assert arm["route"][0] == guard and arm["reservoir"] == right
    edges = [reservoir.edge(u, v) for u, v in zip(arm["route"], arm["route"][1:])]
    tour = edges + edges[-2::-1]
    parked = {tuple(b) for b in stations["parked_bonds"]}
    schedule = st.booking(source["roles"])
    donors = source["charge_matched_reference"]["positive_charge_owners"]
    settings = {}
    withdrawals = [
        reservoir.edge(u, min(set(at(u)) - {v}))
        for u, v in ((left, right), (right, left))
    ]
    assert all(e in parked and guard not in e for e in withdrawals)
    runs = 0
    for signs in product((0, 1), repeat=2):
        blank = reservoir.opening(schedule, donors, at, signs, right)
        for record in blank:
            moved = record
            for bond in tour:
                ((moved, factor),) = reservoir.update(moved, *bond, reservoir.exchange)
                assert factor == 1
            ((swap, factor),) = reservoir.update(
                record, left, right, reservoir.exchange
            )
            assert factor == 1 and swap != record and park.vacancy(moved) == guard
            bonds = park.occupied_bonds([record, swap, moved], at)
            # A sharp load comparison on the two spectator edges measures the
            # actuator work. The full generators provide an independent check.
            for key in (record, swap, moved):
                assert all(
                    dict(key[0]).get(v if u in (left, right) else u, 4) == 4
                    for u, v in withdrawals
                )
            modes = {
                "even": {record: Q(1), swap: Q(1)},
                "odd": {record: Q(1), swap: Q(-1)},
                "guard": {moved: Q(1)},
            }
            readings = {}
            for strength in (Q(1), Q(1, 2), Q(0)):
                energies = {}
                for name, vector in modes.items():
                    live = park.generator(vector, bonds, parked)
                    cut = park.generator(vector, bonds - set(withdrawals), parked)
                    image = {
                        k: strength * live.get(k, 0) + (1 - strength) * cut.get(k, 0)
                        for k in live.keys() | cut.keys()
                    }
                    energy = park.dot(vector, image) / park.dot(vector, vector)
                    assert all(
                        value == energy * vector.get(k, 0) for k, value in image.items()
                    )
                    energies[name] = energy
                gap = energies["odd"] - energies["even"]
                offset = energies["guard"] - energies["even"]
                work = energies["guard"] - (energies["even"] + energies["odd"]) / 2
                assert (
                    gap == 1
                    and offset == 8 * (1 - strength)
                    and work == offset - gap / 2
                )
                readings[str(strength)] = {
                    "odd_minus_even": str(gap),
                    "guard_minus_even": str(offset),
                    "guard_minus_mean_blank": str(work),
                }
            for name, key in [
                ("blank_first", record),
                ("blank_exchanged", swap),
                ("guard", moved),
            ]:
                expected = 0 if name == "guard" else 8
                assert (
                    park.classical_meter(key, bonds)
                    - park.classical_meter(key, bonds - set(withdrawals))
                    == expected
                )
            if settings:
                assert settings == readings
            settings = readings
            runs += 1
    assert runs == 64
    return dict(
        dimer=[left, right],
        guard=guard,
        withdrawn_spectator_load_contacts=withdrawals,
        checked_fine_readings=runs,
        nominal_half_and_removed=settings,
        off_pair_load_on_these_two_contacts={
            "blank_in_either_orientation": 8,
            "guard": 0,
        },
    )


def run(archive):
    transfer = pinned(INPUT / "sphere-transfer.json", TRANSFER_SHA)
    joint = pinned(INPUT / "joint-exterior.json", JOINT_SHA)
    old = HERE.parent / "park.json"
    receipts = json.loads(old.read_bytes())
    results = {}
    for name in receipts["manifests"]:
        folder = archive / name
        assert (
            sha256((folder / "manifest.json").read_bytes()).hexdigest()
            == receipts["manifests"][name]
        )
        if name == "level2":
            _, row = st.small_rows(archive, name)
            source = next(
                s
                for s in transfer["small_spheres"][name]["sources"]
                if s["roles"][2] == 304
            )
            level = name
        else:
            row = st.mounted_rows(archive, int(name.split("-r")[1]))
            source = transfer["level202"]
            level = "level202"
        at = st.services(row)
        stations = receipts["panels"][
            "level202-r3000" if level == "level202" else "level2"
        ]["controls"]
        results[name] = observe(
            at, source, stations, joint[level]["material"]["reservoirs"][2]
        )
    assert results["level202-r3000"] == results["level202-r7904"]
    return dict(
        release=receipts["release"],
        manifests=receipts["manifests"],
        parked_receipt_sha256=sha256(old.read_bytes()).hexdigest(),
        panels=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "source-work.json"
    encoded = json.dumps(run(args.archive), indent=2) + "\n"
    if args.write:
        receipt.write_text(encoded)
    elif encoded != receipt.read_text():
        raise RuntimeError("Different stationary source-work readings")
    print(
        "Verified stationary exchange splitting and the independent guard energy for all three settings."
    )
