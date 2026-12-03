"""Read weak-pair signs with a joint matter-and-electric-link effect."""

from collections import defaultdict
from itertools import product
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN

from .address_reference.experiment import sign_effects


def gauss_residual(label, charges):
    """Subtract the directed link divergence from each endpoint charge."""
    left, right, flux = label
    return charges[left] - flux, charges[right] + flux


def joint_sign_effects(residual, charges):
    """Lift the aligned sign comparison to one local Gauss sector.

    Each matrix entry between different matter charges also shifts the link.
    Compression to this basis preserves positivity and excludes transitions
    that would change either endpoint's total Gauss residual.
    """
    size = len(charges)
    labels = []
    for left, right in product(range(size), repeat=2):
        label = (left, right, charges[left] - residual[0])
        if gauss_residual(label, charges) == residual:
            labels.append(label)
    if not labels:
        raise ValueError("The selected Gauss sector has no two-stock basis")

    indices = [left * size + right for left, right, _ in labels]
    readings = {}
    for axis, (minus, _, plus) in sign_effects().items():
        opposite = sp.kronecker_product(minus, plus) + sp.kronecker_product(plus, minus)
        equal = sp.kronecker_product(minus, minus) + sp.kronecker_product(plus, plus)
        opposite = opposite.extract(indices, indices)
        equal = equal.extract(indices, indices)
        readings[axis] = {
            "opposite": opposite,
            "equal": equal,
            "outside_weak": sp.eye(len(labels)) - opposite - equal,
        }
    return labels, readings


def compare_signs(density, effects):
    """Return exact probabilities for every joint detector outcome."""
    comparison = {}
    for axis, outcomes in effects.items():
        values = {outcome: (effect * density).trace() for outcome, effect in outcomes.items()}
        if sum(values.values()) != 1 or any(value < 0 for value in values.values()):
            raise ValueError("The sign comparison does not resolve a probability distribution")
        comparison[axis] = {outcome: str(value) for outcome, value in values.items()}
    return comparison


def strict_birth_comparison(incoming, charges, written):
    """Compare a strict birth to relative-phase and unread-link controls.

    Each write term supplies its collar record, outgoing basis label and
    amplitude. The local Gauss sector is selected by the incoming charges
    and flux before the joint sign measurement.
    """
    residual = gauss_residual(incoming, charges)
    labels, effects = joint_sign_effects(residual, charges)
    size = len(labels)
    positions = {label: index for index, label in enumerate(labels)}
    columns = defaultdict(lambda: sp.zeros(size, 1))
    for collar, label, amplitude in written:
        if label not in positions:
            raise ValueError("The material write changed the local Gauss residual")
        columns[collar][positions[label]] += amplitude
    intact = sum((column * column.H for column in columns.values()), sp.zeros(size))
    phase_flip = sp.diag(*(-1 if left == WEAK_DOWN else 1 for left, _, _ in labels))
    unread_link = sp.Matrix(
        size,
        size,
        lambda i, j: intact[i, j] if labels[i][2] == labels[j][2] else 0,
    )
    flux_weights = defaultdict(lambda: sp.S.Zero)
    for i, (_, _, flux) in enumerate(labels):
        if intact[i, i] != 0:
            flux_weights[flux] += intact[i, i]
    return {
        "gauss_residual": list(residual),
        "sharp_flux_weights": {flux: str(weight) for flux, weight in sorted(flux_weights.items())},
        "joint": compare_signs(intact, effects),
        "phase_reversed": compare_signs(phase_flip * intact * phase_flip, effects),
        "material_only": compare_signs(unread_link, effects),
    }


def replay():
    """Verify the whole detector distribution on both strict birth orientations."""
    expected_signs = {
        "joint": ("1", "1", "1"),
        "phase_reversed": ("0", "0", "1"),
        "material_only": ("1/2", "1/2", "1"),
    }
    readings = {}
    for orientation, left, right, shifted_flux in (
        ("double_to_vacancy", DOUBLE, VACANT, 3),
        ("vacancy_to_double", VACANT, DOUBLE, -3),
    ):
        written = (
            (term.collar, (term.left, term.right, term.flux), term.amplitude)
            for term in repair_terms(left, right, 0)
        )
        panel = strict_birth_comparison((left, right, 0), CHARGE_THIRDS, written)
        if panel["sharp_flux_weights"] != {0: "1/2", shifted_flux: "1/2"}:
            raise ValueError(f"Unexpected sharp link reading for {orientation}")
        for arm, signs in expected_signs.items():
            for axis, opposite in zip("XYZ", signs, strict=True):
                expected = {"opposite": opposite, "equal": str(1 - sp.Rational(opposite)), "outside_weak": "0"}
                if panel[arm][axis] != expected:
                    raise ValueError(f"Unexpected {orientation} {arm} {axis} comparison")
        readings[orientation] = panel
    return readings


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
