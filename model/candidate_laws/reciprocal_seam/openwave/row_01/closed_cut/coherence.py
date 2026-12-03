"""Check the original weak-sign readout after coherent electric-flux dressing."""

from collections import defaultdict
from itertools import product

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write

from ...row_04.address_reference.experiment import sign_effects
from ..regional_moments import calibrated_turns
from .read import M, transfer


WEAK = [WEAK_UP, WEAK_DOWN]
WEAK_PAIRS = list(product(WEAK, repeat=2))


def material_density(inputs, charge, dress):
    """Trace out the collar and a link prepared in one sharp flux value."""
    blocks = defaultdict(lambda: sp.zeros(4, 1))
    for (coin, contrast, left, right), amplitude in charged_write(*inputs).items():
        outputs = (left, right)
        shift = transfer(0, 1, inputs, outputs, charge) % M if dress else 0
        blocks[coin, contrast, shift][WEAK_PAIRS.index(outputs)] = amplitude
    return sum((vector * vector.H for vector in blocks.values()), sp.zeros(4))


def check_signs():
    _, _, charge = calibrated_turns()
    singlet = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    singlet_effect = singlet * singlet.H
    opposite = {}
    for axis, (minus, _, plus) in sign_effects().items():
        m, p = (effect.extract(WEAK, WEAK) for effect in (minus, plus))
        opposite[axis] = sp.kronecker_product(m, p) + sp.kronecker_product(p, m)

    for orientation in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        for dress in (False, True):
            density = material_density(orientation, charge, dress)
            acceptance = (singlet_effect * density).trace()
            signs = {axis: (effect * density).trace() for axis, effect in opposite.items()}
            expected = sp.Rational(1, 2) if dress else sp.Integer(1)
            if density.trace() != 1 or acceptance != expected or signs != {
                "X": expected, "Y": expected, "Z": 1,
            }:
                raise ValueError("The material-only singlet readout differs")
            preparation = "with link dressing" if dress else "native write"
            print(f"{orientation}, {preparation}. Singlet {acceptance}, opposite signs {signs}")


if __name__ == "__main__":
    check_signs()
