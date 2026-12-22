"""Read an order-independent Gauss displacement and a complete prepared field refund."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, eye, ones, zeros

from model.executable_model.carrier import cell

from .....observer_atlas.smart_batch.records import counts, radius
from .....row_20.comparison_green.instrument import lean_labels
from ..dressed_flux.__main__ import STEP, geometry
from ..persistent_x_loop.__main__ import PORTS, archive_panels, lab
from ..shared_gauge_link.__main__ import dressed_exchange, exchange, local_turn, ready, tag
from ..x_extended_rod.__main__ import conserved_contact_rungs, directed_seams, registered
from ..x_hop_reciprocity.__main__ import exact_shell_read
from ..x_kinetic_range.__main__ import plain
from ..x_probe_work.__main__ import booked_turn, meter_hold


OUT = Path(__file__).with_name("receipt.json")
EARLIER = Path(__file__).parent.parent / "x_return_ruler" / "receipt.json"
PATHS = {1: ((8, 9), (8, 6, 10), (8, 6, 10, 11)),
         2: ((8, 1, 9), (8, 7, 10), (8, 7, 10, 11))}
SEEDS = (111337, 111347)
OFFERS = 2**22
TOL = 2e-11


def appointments(day, start, route):
    """Place retained transfers in the original menu order, with booked waits."""
    line = list(range(30) if day == 1 else reversed(range(30)))
    offset = line.index(start)
    line = line[offset:] + line[:offset]
    agenda = []
    for left, right in directed_seams(route):
        seam = registered(left, right)
        while line[len(agenda) % len(line)] != seam:
            agenda.append((line[len(agenda) % len(line)], left, left))
        agenda.append((seam, left, right))
    return agenda


def carried_tag(incoming, agenda, operators):
    """Check that the original X and the moved link reach every accepted arm."""
    original = [tag(np.eye(3)[0], p == PORTS[0]) for p in range(12)]
    for frame, port in zip(incoming, PORTS, strict=True):
        original[port] = tag(frame[:, 0], port == PORTS[0])
    permutation = dressed_exchange()
    branches = [(original, original[PORTS[0]][3:])]
    for index, home, destination in agenda:
        _, turn, generator = operators[index]
        next_branches = []
        if home == destination:
            incident = lab.law.LABELLING[index]
            for stocks, reference in branches:
                updated = list(stocks)
                for endpoint in incident:
                    updated[endpoint] = turn @ updated[endpoint]
                rotated = turn[3:, 3:] @ reference if home in incident else reference
                next_branches.append((updated, rotated))
        else:
            conserved_contact_rungs(turn, generator, permutation)
            for stocks, reference in branches:
                launch = ready(stocks[home], stocks[destination])
                moved = exchange(launch, permutation)
                for sign in (1, -1):
                    offered = (launch + sign * moved) / 2
                    parked, carried = stocks[destination], stocks[home]
                    rotated = reference
                    if sign < 0:
                        offered = local_turn(offered, turn)
                        parked, carried = turn @ parked, turn @ carried
                        rotated = turn[3:, 3:] @ reference
                    accepted = offered[:3, 3:, 2]
                    np.testing.assert_allclose(accepted, sign * np.outer(parked[:3], carried[3:]) / 2,
                                               atol=TOL, rtol=0)
                    updated = list(stocks)
                    updated[home], updated[destination] = parked, carried
                    next_branches.append((updated, rotated))
        branches = next_branches
    terminal = agenda[-1][2]
    for stocks, reference in branches:
        np.testing.assert_allclose(abs(np.vdot(reference, stocks[terminal][3:]))**2, 1, atol=TOL, rtol=0)
    return len(branches)


def field_records(agenda, boundary, curl, project, point_fields):
    """Record separate electric and magnetic terms in the staggered energy."""
    h = Rational(str(STEP))
    a0 = zeros(boundary.cols, 1)
    e0 = point_fields[:, PORTS[0]]
    a1 = -h * e0
    base = e0.dot(e0) / 2
    laplace = curl.T * curl
    prior_energy = base
    ledgers = []
    displacement = zeros(boundary.cols, 1)
    for service, left, right in agenda:
        moved = zeros(boundary.cols, 1)
        if left != right:
            moved[service] = 1 if left < right else -1
        assert boundary * moved == eye(12)[:, right] - eye(12)[:, left]
        displacement += moved
        a2 = 2*a1 - a0 + h**2 * (-moved/h - laplace*a1)
        previous, electric = (a0 - a1)/h, (a1 - a2)/h
        assert boundary * electric == eye(12)[:, right] - ones(12, 1)/12
        magnetic = (curl * a1).dot(curl * a2) / 2
        energy = electric.dot(electric)/2 + magnetic
        work = (previous + electric).dot(moved) / 2
        assert energy - prior_energy == work
        if left != right:
            ledgers.append({"seam_index": service, "left": left, "right": right,
                            "midpoint_work": Fraction(work), "booked_field_energy": Fraction(energy)})
        else:
            assert work == 0
        a0, a1, prior_energy = a1, a2, energy
    terminal = point_fields[:, agenda[-1][2]]
    gradient = project * (electric - e0)
    assert gradient == terminal - e0 == project * displacement
    transverse = electric - terminal
    assert boundary * transverse == zeros(12, 1) and terminal.dot(transverse) == 0
    assert terminal.dot(terminal)/2 == base
    electric_refund = electric.dot(electric)/2 - base
    assert electric_refund == transverse.dot(transverse)/2
    assert energy - base == electric_refund + magnetic
    magnetic_before, magnetic_after = curl * a0, curl * a1
    assert magnetic_before.dot(magnetic_after)/2 == magnetic
    assert curl * terminal == zeros(curl.rows, 1)
    return {
        "interim_ledger": ledgers, "endpoint_displacement_squared": Fraction(gradient.dot(gradient)),
        "terminal_gradient": list(gradient), "observed_signed_link_sum": list(displacement),
        "terminal_electric_surplus": Fraction(electric_refund),
        "two_time_magnetic_term": Fraction(magnetic),
        "terminal_electric_snapshot": list(electric),
        "terminal_two_magnetic_snapshots": [list(magnetic_before), list(magnetic_after)],
        "reset_electric_snapshot": list(terminal),
        "total_refundable_surplus": Fraction(energy - base),
        "base_field_energy": Fraction(base),
    }


def refund_gate(surplus, credit):
    """A reversible field-store swap acts only at equal total energy."""
    second = Matrix.diag(surplus, credit)
    admitted = surplus == credit
    operation = Matrix([[0, 1], [1, 0]]) if admitted else eye(2)
    assert operation.T * operation == eye(2) and operation*second == second*operation
    assert bool(operation[1, 0]) == admitted
    return admitted


def read_store(records):
    """Pay every admitted move, then offer both terminal collection operations."""
    works = [entry["midpoint_work"] for entry in records["interim_ledger"]]
    running = [sum(works[:i]) for i in range(len(works) + 1)]
    reserve = max(running)
    stock = [reserve - net for net in running]
    assert all(x >= 0 for x in stock)
    stop_rates, active = [], Fraction(1)
    base = records["base_field_energy"]
    for i, entry in enumerate(records["interim_ledger"]):
        field_work = entry["midpoint_work"]
        gap = field_work - (stock[i] - stock[i+1])
        readouts = exact_shell_read(gap)
        rejected = sum(rate for (_, moved), rate in readouts.items() if moved == 0)
        stop_rates.append(active * rejected)
        active *= 1 - rejected
        assert stock[i+1] + entry["booked_field_energy"] == reserve + base
    assert sum(stop_rates) + active == 1 and active == 1 / 2**len(works)
    full_refund = records["total_refundable_surplus"]
    electric = records["terminal_electric_surplus"]
    assert reserve == stock[-1] + full_refund
    full, partial = refund_gate(full_refund, full_refund), refund_gate(full_refund, electric)
    assert full and partial == (records["two_time_magnetic_term"] == 0)
    return {
        "reserve": reserve, "store_by_completed_crossings": stock, "early_refusal_rates": stop_rates,
        "tagged_arrival_rate": active, "full_refund_accepted": full, "electric_only_refund_accepted": partial,
        "refunded_store_on_accepted_arrival": reserve, "terminal_field_after_accepted_drain": base,
        "net_store_work_on_full_arrival": Fraction(0),
    }


def sample_routes(day, path, material, field, store):
    active = store["tagged_arrival_rate"]
    law = [*store["early_refusal_rates"], active, Fraction(0)]
    if store["electric_only_refund_accepted"]:
        electric_control = law[:]
    else:
        electric_control = [*store["early_refusal_rates"], Fraction(0), active]
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day, *path])
        recorded = {name: counts(rng, list(map(float, p)), OFFERS)
                    for name, p in (("complete_refund", law), ("electric_only", electric_control))}
        assert abs(recorded["complete_refund"][-2] / OFFERS - float(active)) < radius(OFFERS)
        assert recorded["complete_refund"][-1] == 0
        assert recorded["electric_only"][-1 if store["electric_only_refund_accepted"] else -2] == 0
        banks.append({name: row.tolist() for name, row in recorded.items()})
    return {"sweep": day, "path": path, "accepted_material_parity_words": material,
            "electric_and_magnetic_reads": field, "controller": store, "sampled_banks": banks}


def portal_rulers():
    b, c, _ = geometry(lean_labels(cell()))
    boundary, curl = Matrix(b.tolist()), Matrix(c.tolist())
    assert curl * boundary.T == zeros(curl.rows, boundary.rows)
    green = (boundary*boundary.T + ones(12)/12).inv()
    components = boundary.T * green
    project = components * boundary
    point_fields = components * (eye(12) - ones(12)/12)
    assert project*project == project == project.T
    assert point_fields.rank() == 11
    return boundary, curl, project, point_fields


def serial(value):
    if isinstance(value, dict):
        return {key: serial(child) for key, child in value.items()}
    if isinstance(value, (list, tuple)):
        return [serial(child) for child in value]
    if isinstance(value, (Fraction, Rational)):
        return str(value)
    return plain(value)


def run():
    panels, archive = archive_panels()
    previous = EARLIER.read_bytes()
    checkpoint = json.loads(previous)
    assert checkpoint["archive"] == archive
    boundary, curl, project, point_fields = portal_rulers()
    native = json.loads(lab.RECEIPT.read_bytes())["capture"]
    comparisons = []
    for day, _, incoming, visits in panels:
        if day not in PATHS:
            continue
        bank = np.frombuffer(bytes.fromhex(native[f"sign{day}"]), "u1").reshape(2, 33)[0, :30]
        authenticated = list(enumerate(map(int, bank)))
        operators = [booked_turn(edge, authenticated) for edge in lab.law.LABELLING]
        for _, turn, generator in operators:
            meter_hold(turn, generator)
        for path in PATHS[day]:
            agenda = appointments(day, visits[0][0], path)
            field = field_records(agenda, boundary, curl, project, point_fields)
            material = carried_tag(incoming, agenda, operators)
            store = read_store(field)
            assert material == 2**(len(path) - 1) and store["tagged_arrival_rate"] == 1 / material
            comparison = sample_routes(day, path, material, field, store)
            comparison["booked_waits"] = len(agenda) - len(path) + 1
            comparison["local_orbital_rung_work"] = 0
            comparisons.append(comparison)
    distances = [Fraction(11, 30), Fraction(7, 15), Fraction(1, 2)]
    assert [c["electric_and_magnetic_reads"]["endpoint_displacement_squared"] for c in comparisons] == distances*2
    assert any(c["controller"]["electric_only_refund_accepted"] for c in comparisons)
    assert any(not c["controller"]["electric_only_refund_accepted"] for c in comparisons)
    return serial({
        "archive": archive, "earlier_return_ruler_sha256": sha256(previous).hexdigest(),
        "endpoint_gradient_chart_dimension": 11, "endpoint_squared_distances_to_9_10_11": distances,
        "normalized_squared_distances": [distance / distances[0] for distance in distances],
        "normalized_distances": [sqrt(distance / distances[0]) for distance in distances],
        "supplied_field_step": STEP, "offers_per_refund_panel": OFFERS, "seeds": SEEDS,
        "comparisons": comparisons,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    report = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != report:
        raise SystemExit("Held X Gauss displacement and terminal refund differ from the receipt")
    print("Verified booking-independent Gauss distances and the complete same-arrival field refunds.")


if __name__ == "__main__":
    main()
