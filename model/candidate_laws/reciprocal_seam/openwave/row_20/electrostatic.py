"""Read the time-averaged electric potential of a strict one-cell birth."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json

from sympy import Matrix, zeros

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ..row_01.regional_moments import calibrated_turns
from ..row_01.seam_field.measure import DONOR, H, HOME, carrier


SAMPLES = 24


def sharp_seams(field, edges):
    """Collect the signed records in the registered seam orientations."""
    return Matrix([field.read(a, b) for a, b in edges])


def field_energy(electric, magnetic, curl):
    return electric.dot(electric) + magnetic.dot(magnetic) - H * electric.dot(curl * magnetic)


def shell_readings(edges, potential):
    """Read the centred Green comparison on each ordinary port-hop shell."""
    frontier = {HOME}
    reached = set(frontier)
    means = []
    for _ in range(3):
        frontier = ({b for a, b in edges if a in frontier}
                    | {a for a, b in edges if b in frontier}) - reached
        reached.update(frontier)
        values = {potential[port] for port in frontier}
        assert len(values) == 1
        means.append(values.pop())
    assert len(reached) == len(potential) and means == [F(-2, 165), F(7, 165), F(2, 33)]
    return means


def mean_reading(field, edges, divergence, curl, expected_charge, green):
    """Collect face records by differencing the observed seam circulations."""
    received = zeros(len(edges), 1)
    magnetic = zeros(curl.cols, 1)
    energy = field_energy(sharp_seams(field, edges) - green, magnetic, curl)
    for _ in range(SAMPLES):
        electric = sharp_seams(field, edges)
        assert divergence * electric == expected_charge
        assert field_energy(electric - green, magnetic, curl) == energy
        received += electric
        magnetic -= H * curl.T * electric
        field.step(H)
    electric = sharp_seams(field, edges)
    assert field_energy(electric - green, magnetic, curl) == energy
    return received / SAMPLES, magnetic, energy


def verify():
    edges, faces, div, curls, _, compensator, (receiver, _), _ = carrier()
    assert (DONOR, HOME, compensator, edges[receiver]) == (0, 1, 5, (7, 10))
    divergence, curl = Matrix(div.tolist()), Matrix(curls.tolist())
    assert divergence * curl == zeros(divergence.rows, curl.cols)
    assert divergence.rank() == divergence.rows - 1
    independent_faces = list(curl.rref()[1])
    cycles = curl[:, independent_faces]
    assert cycles.cols == len(edges) - (divergence.rows - 1)
    assert max(sum(abs(x) for x in curl.row(i)) for i in range(curl.rows)) == 2
    assert max(sum(abs(x) for x in curl.col(i)) for i in range(curl.cols)) == 3

    # Phi has reference zero at the last port. Each difference is read on an
    # oriented seam with the same calibration as the time series.
    reduced = divergence[:-1, :]
    inverse_laplacian = (reduced * reduced.T).inv()
    green_operator = reduced.T * inverse_laplacian
    recovery = cycles * (cycles.T * cycles).inv()
    _, _, calibrated = calibrated_turns()
    assert tuple(calibrated) == CHARGE_THIRDS
    # The held comparison at 7–10 has an independent weak charge at 7.
    # Three colour references balance it before either birth herald is read.
    initial = {(DONOR, compensator): -3, (2, 6): 1, (6, 7): 2, (8, 7): 1}
    before_charge = zeros(divergence.rows, 1)
    before_charge[DONOR] = CHARGE_THIRDS[DOUBLE]
    before_charge[compensator] = 3
    for port in (2, 6, 8):
        before_charge[port] = CHARGE_THIRDS[1]
    before_charge[7] = CHARGE_THIRDS[WEAK_DOWN]

    fields = {}
    exact, means, bound_sq = {}, {}, {}
    birth_currents = {}
    for name, label in (("charge_at_donor", WEAK_UP), ("charge_at_home", WEAK_DOWN)):
        field = ElectricField(edges, initial, faces=faces)
        assert divergence * sharp_seams(field, edges) == before_charge
        terms = repair_terms(DOUBLE, VACANT, field.read(DONOR, HOME))
        herald = [term for term in terms if term.right == label]
        assert sum(term.amplitude ** 2 for term in herald) == F(1, 2)
        prepared = herald[0]
        field.apply_term(DONOR, HOME, prepared)
        charge = before_charge.copy()
        charge[DONOR], charge[HOME] = CHARGE_THIRDS[prepared.left], CHARGE_THIRDS[prepared.right]
        records = sharp_seams(field, edges)
        birth_currents[name] = records
        green = green_operator * charge[:-1, :]
        assert divergence * green == charge and curl.T * green == zeros(curl.cols, 1)
        mean, magnetic, energy = mean_reading(deepcopy(field), edges, divergence, curl, charge, green)
        observed_error = -recovery * magnetic[independent_faces, :] / (H * SAMPLES)
        assert mean - green == observed_error
        # The 2 in this squared bound follows from ||C||² <= 6 and h = 1/3,
        # which give a conserved quadratic at least half the squared norm.
        bound_sq[name] = 2 * energy * recovery.row(receiver).dot(recovery.row(receiver)) / (H * SAMPLES) ** 2
        assert observed_error[receiver] ** 2 <= bound_sq[name]
        exact[name], means[name] = green[receiver] / 3, mean[receiver] / 3
        # Two native face steps reach the selected disjoint seam.
        field.step(H)
        field.step(H)
        fields[name] = field

    donor, home = "charge_at_donor", "charge_at_home"
    a, b = edges[receiver]
    assert (fields[home].read(a, b) - fields[donor].read(a, b)) / 3 == F(-1, 81)
    assert exact[home] - exact[donor] == F(-1, 20)
    birth_curl = curl.T * (birth_currents[home] - birth_currents[donor])
    assert sorted(abs(x) for x in birth_curl if x) == [3, 3]

    # Average the finite Green comparison over the eleven positions of a
    # positive compensating reference. This diagnostic uses port-hop shells.
    point_charge = Matrix([F(-1) if port == HOME else F(1, 11) for port in range(divergence.rows)])
    potential = list(inverse_laplacian * point_charge[:-1, :]) + [0]
    offset = sum(potential) / len(potential)
    radial = shell_readings(edges, [value - offset for value in potential])
    slope = 2 * (radial[0] - radial[1])
    intercept = radial[0] - slope
    assert radial[2] == intercept + slope / 3

    # Both probe gates see the same sharp material and different local fluxes.
    # Compare every material and collar amplitude as well as the charged arm.
    signed_probes = [fields[name].read(a, b) for name in (donor, home)]
    for left, right in product(range(len(CHARGE_THIRDS)), repeat=2):
        signatures = [
            tuple((term.left, term.right, term.collar, term.amplitude)
                  for term in repair_terms(left, right, flux))
            for flux in signed_probes
        ]
        assert signatures[0] == signatures[1]
    for name, field in fields.items():
        flux = field.read(a, b)
        quiet, = repair_terms(WEAK_DOWN, VACANT, flux)
        assert (quiet.left, quiet.right, quiet.amplitude, quiet.flux) == (WEAK_DOWN, VACANT, 1, flux)
        exchange = swap_term(WEAK_DOWN, VACANT, flux)
        assert (exchange.left, exchange.right, exchange.amplitude, exchange.flux - flux) == (
            VACANT, WEAK_DOWN, 1, 3,
        ), name

    return {
        "source_ports": [DONOR, HOME],
        "held_charge_probe": [a, b],
        "face_updates_before_probe": 2,
        "held_signed_seam_contrast_in_e": str(F(-1, 81)),
        "static_voltage_contrast_in_seam_read_units": str(exact[home] - exact[donor]),
        "averaging_samples": SAMPLES,
        "averaged_voltage_contrast_in_seam_read_units": float(means[home] - means[donor]),
        "squared_average_error_bound_by_herald": {k: str(v / 9) for k, v in bound_sq.items()},
        "birth_contrast_nonzero_face_circulations_in_e": [str(x / 3) for x in birth_curl if x],
        "uniform_reference_green_comparison_by_port_hops": [str(x) for x in radial],
        "port_hop_fit_a_over_h_plus_b": {"a": str(slope), "b": str(intercept)},
        "quiet_charge_transfer_probability_both_heralds": 0,
        "booked_charge_transfer_probability_both_heralds": 1,
        "material_columns_checked": len(CHARGE_THIRDS) ** 2,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
