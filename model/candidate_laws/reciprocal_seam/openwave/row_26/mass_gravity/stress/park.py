"""Test a common exchange park and an energy-conserving work meter on the negative arm."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from .balance import HERE, INPUT, JOINT_SHA, TRANSFER_SHA, location, pinned
from ...guard_reconstruction import joint_exterior, reservoir
from ...guard_reconstruction import sphere_transfer as st


def occupied_bonds(wave, at):
    return {
        reservoir.edge(u, v) for stocks, _, _ in wave for u, _ in stocks for v in at(u)
    }


def generator(wave, bonds, parked=frozenset()):
    """Apply the registered electric, load and reciprocal exchange operators exactly."""
    result = Counter()
    for key, amp in wave.items():
        stocks, field = dict(key[0]), dict(key[1])
        diagonal = sum((Q(f**2, 2) for f in field.values()), Q(0))
        for a, b in bonds:
            diagonal += (
                reservoir.KAPPA
                * (reservoir.load(stocks.get(a, 4)) - reservoir.load(stocks.get(b, 4)))
                ** 2
            )
            if (a, b) in parked:
                continue
            ((target, coefficient),) = reservoir.update(key, a, b, reservoir.exchange)
            assert coefficient == 1
            if target != key:
                diagonal += Q(1, 2)
                result[target] -= amp / 2
        result[key] += amp * diagonal
    return {key: amp for key, amp in result.items() if amp}


def dot(a, b):
    return sum((v * b.get(k, 0) for k, v in a.items()), Q(0))


def vacancy(key):
    (owner,) = [u for u, s in key[0] if s == 0]
    return owner


def classical_meter(key, bonds):
    """Energy on a sharp material record, with only the load and electric meters."""
    stocks, field = dict(key[0]), dict(key[1])
    return sum(Q(f**2, 2) for f in field.values()) + sum(
        reservoir.KAPPA
        * (reservoir.load(stocks.get(a, 4)) - reservoir.load(stocks.get(b, 4))) ** 2
        for a, b in bonds
    )


def dimer_station(waves, at, donor, guard, hops):
    """On identically booked copies, read the untouched stocks, then the one live dimer's parity."""
    dimer = reservoir.edge(
        donor, min(v for v in at(donor) if len(at(v)) == len(at(donor)))
    )
    orbit = set()
    for w in waves:
        for key in w:
            ((image, _),) = reservoir.update(key, *dimer, reservoir.exchange)
            orbit.update([key, image])
    bonds = occupied_bonds(orbit, at)
    # Outside these finitely many holds, every exchange except the dimer acts
    # identically on the prepared material records and remains enrolled.
    parked = set()
    for bond in bonds - {dimer}:
        if any(
            next(reservoir.update(key, *bond, reservoir.exchange))[0] != key
            for key in orbit
        ):
            parked.add(bond)
    weights = [Counter(), Counter()]
    spectra = [Counter(), Counter()]
    energy_by_key = [{}, {}]
    for i, w in enumerate(waves):
        for key, amp in w.items():
            ((image, coefficient),) = reservoir.update(key, *dimer, reservoir.exchange)
            assert coefficient == 1
            assert sum(vacancy(k) == guard for k in (key, image)) == 2 * i
            base = classical_meter(key, bonds)
            # In each orbit the diagonal meter must be scalar for the parity
            # eigenvectors to remain stationary with the outcome retained.
            assert classical_meter(image, bonds) == base
            readings = [(0, Q(1))] if image == key else [(0, Q(1, 2)), (1, Q(1, 2))]
            energy_by_key[i][key] = {}
            for parity, probability in readings:
                vector = Counter({key: Q(1)})
                if image != key:
                    vector[image] = Q((-1) ** parity)
                # Independent full-bond test of the two-record spectral formula.
                hx = generator(vector, bonds, parked)
                assert all(
                    hx.get(k, 0) == (base + parity) * vector.get(k, 0)
                    for k in hx.keys() | vector.keys()
                )
                assert probability == Q(1) / dot(vector, vector)
                weights[i][parity] += amp**2 * probability
                spectra[i][base + parity] += amp**2 * probability
                energy_by_key[i][key][parity] = base + parity
    differences = defaultdict(set)
    tagged_destinations = set()
    closed_assembly = Counter()
    for key in waves[0]:
        mapped = key
        for pair in [*hops, *reversed(hops[:-1])]:
            ((mapped, _),) = reservoir.update(mapped, *pair, reservoir.exchange)
        assert waves[0][key] == waves[1][mapped]
        for parity, energy in energy_by_key[0][key].items():
            material_change = energy_by_key[1][mapped][0] - energy
            differences[parity].add(material_change)
            assert material_change + parity == 0
            # The second label is an independent two-level work store. The
            # original tour bijection and retained outcome make this map injective.
            destination = (mapped, parity)
            assert destination not in tagged_destinations
            tagged_destinations.add(destination)
            closed_assembly[material_change + parity] += waves[0][key] ** 2 / 2
    assert differences == {0: {0}, 1: {-1}} and closed_assembly == {0: 1}
    delta = sum(x * p for x, p in spectra[1].items()) - sum(
        x * p for x, p in spectra[0].items()
    )
    assert weights == [{0: Q(1, 2), 1: Q(1, 2)}, {0: 1}] and delta == Q(-1, 2)
    return dict(
        dimer=dimer,
        parked_bonds=sorted(parked),
        conditional_energy_differences={
            str(parity): list(map(str, sorted(values)))
            for parity, values in sorted(differences.items())
        },
        energy_spectra=[
            {str(e): str(p) for e, p in sorted(spec.items())} for spec in spectra
        ],
        parity_probabilities=[
            {str(k): str(v) for k, v in sorted(we.items())} for we in weights
        ],
        energy_change=str(delta),
        ideal_tagged_store=dict(
            credits=[0, 1],
            probability_each="1/2",
            enclosed_change=0,
            equal_energy_transitions=len(tagged_destinations),
        ),
    )


def exchange_action(vector, bond):
    """Apply (I − S)/2 to a possibly unnormalized vector."""
    swapped = Counter()
    for key, amp in vector.items():
        ((image, coefficient),) = reservoir.update(key, *bond, reservoir.exchange)
        assert coefficient == 1
        swapped[image] += amp
    return {
        key: (vector.get(key, 0) - swapped.get(key, 0)) / 2
        for key in vector.keys() | swapped.keys()
    }


def compare(at, info, arm):
    guard = info["roles"][2]
    donor = arm["reservoir"]
    route = arm["route"]
    assert route[0] == guard and route[-1] == donor and donor not in at(guard)
    gates = [reservoir.edge(u, v) for u in (donor, guard) for v in sorted(at(u))]
    assert len(set(gates)) == len(gates) == 6
    hops = list(zip(route, route[1:]))
    assert all(v in at(u) and u in at(v) for u, v in hops)
    schedule = st.booking(info["roles"])
    donors = info["charge_matched_reference"]["positive_charge_owners"]
    signs_readings = {}
    fixed_controls = None
    for signs in product((0, 1), repeat=2):
        before = reservoir.opening(schedule, donors, at, signs, donor)
        after = before
        for pair in [*hops, *reversed(hops[:-1])]:
            after = reservoir.stroke(after, pair, reservoir.exchange)
        assert (location(before), location(after)) == ({donor: 1}, {guard: 1})
        waves = (before, after)
        h = [generator(w, occupied_bonds(w, at)) for w in waves]
        means = [dot(w, hw) for w, hw in zip(waves, h)]
        variances = [dot(hw, hw) - m**2 for hw, m in zip(h, means)]
        assert all(
            m == sum(reservoir.energy(w, at).values()) for m, w in zip(means, waves)
        )
        delta = means[1] - means[0]
        assert delta == Q(-1, 2)
        # Selecting any subset of the six enrolled exchanges retains its native
        # coefficient. Loads, electric self energy and all other terms stay live.
        gate_ops = [[exchange_action(w, edge) for edge in gates] for w in waves]
        gains = [dot(after, b) - dot(before, a) for a, b in zip(*gate_ops)]
        assert sum(gains) == delta
        by_count = Counter()
        min_leak = {}
        for live in product((False, True), repeat=6):
            work = delta - sum(g for g, enabled in zip(gains, live) if not enabled)
            escapes = []
            for i, (w, site) in enumerate(zip(waves, (donor, guard))):
                # Project H_park |w> outside the reader's initial vacancy address.
                exterior = {k: v for k, v in h[i].items() if vacancy(k) != site}
                for enabled, op in zip(live, gate_ops[i]):
                    if not enabled:
                        for key, amp in op.items():
                            if vacancy(key) != site:
                                exterior[key] = exterior.get(key, 0) - amp
                escapes.append(dot(exterior, exterior))
            assert escapes == [Q(sum(live[:3]), 4), Q(sum(live[3:]), 4)]
            by_count[(work, sum(escapes))] += 1
            min_leak[work] = min(min_leak.get(work, sum(escapes)), sum(escapes))
        held_overlap = dot(before, h[1])
        assert held_overlap == dot(after, h[0]) == 0
        assert min_leak[Q(-1, 2)] == Q(1, 4) and min_leak[0] == 0
        reduced = [Q(1, 3)] * 3 + [Q(0)] * 3
        assert sum(x * g for x, g in zip(reduced, gains)) == Q(-1, 2)
        assert sum(x**2 for x in reduced) / 4 == Q(1, 12)
        dimer = dimer_station(waves, at, donor, guard, hops)
        controls = dict(
            dimer=dimer.pop("dimer"),
            parked_bonds=dimer.pop("parked_bonds"),
            exchange_change_by_gate=list(map(str, gains)),
            minimum_sum_escape_coefficients_at_fixed_work={
                str(k): str(v) for k, v in sorted(min_leak.items())
            },
            binary_gate_counts=[
                dict(work=str(work), sum_escape=str(esc), configurations=n)
                for (work, esc), n in sorted(by_count.items())
            ],
        )
        if fixed_controls is None:
            fixed_controls = controls
        assert controls == fixed_controls
        signs_readings["".join(map(str, signs))] = dict(
            stationary_dimer=dimer,
            all_live_means=list(map(str, means)),
            all_live_variances=list(map(str, variances)),
            all_live_variance_change=str(variances[1] - variances[0]),
        )
    compact_dimensions = {}
    for center in (guard, *fixed_controls["dimer"]):
        dimensions = [
            joint_exterior.compact_control(
                joint_exterior.neighbourhood(center, at, radius), at
            )
            for radius in (1, 2, 3)
        ]
        assert dimensions == [0, 0, 0]
        compact_dimensions[str(center)] = dimensions
    return dict(
        all_live_upper_single_control=dict(
            radii=[1, 2, 3], dimensions_by_center=compact_dimensions
        ),
        guard=guard,
        reservoir=donor,
        gates=gates,
        controls=fixed_controls,
        signs=signs_readings,
    )


def run(archive):
    old = pinned(INPUT / "joint-exterior.json", JOINT_SHA)
    transfer = pinned(INPUT / "sphere-transfer.json", TRANSFER_SHA)
    panels = {}
    for name in ("level2", "level202-r3000", "level202-r7904"):
        if name == "level2":
            _, row = st.small_rows(archive, name)
            info = next(
                s
                for s in transfer["small_spheres"][name]["sources"]
                if s["roles"][2] == 304
            )
            ref = old[name]
        else:
            cut = int(name.split("-r")[1])
            row = st.mounted_rows(archive, cut)
            info, ref = transfer["level202"], old["level202"]
        panels[name] = compare(st.services(row), info, ref["material"]["reservoirs"][2])
    assert panels["level202-r3000"] == panels["level202-r7904"]
    panels["level202-r7904"] = {"identical_to": "level202-r3000"}
    return dict(
        release=old["release"],
        manifests=old["manifests"],
        preparation_sha256=TRANSFER_SHA,
        original_arms_sha256=JOINT_SHA,
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    receipt = HERE / "park.json"
    encoded = json.dumps(result, indent=2) + "\n"
    if args.write:
        receipt.write_text(encoded)
    elif encoded != receipt.read_text():
        raise SystemExit("Different parked-source comparison.")
    print(
        "Verified the common parks and source-energy moments on three gateway panels."
    )
