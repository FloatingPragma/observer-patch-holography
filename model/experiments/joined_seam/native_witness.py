"""A neutral determinant witness for native internal response on a joined triangle."""

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import CELL_SEAMS
from .replay import DOUBLE, KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write


TRIANGLE = (0, 1, 5)
CLOCK_EDGE = (2, 3)
CODE = tuple(stock for stock, load in enumerate(LOADS) if load == 1)
DIM = len(CODE)
I = sp.eye(DIM)
UP = CODE.index(WEAK_UP)
DOWN = CODE.index(WEAK_DOWN)
OMEGA = (sp.kronecker_product(I[:, UP], I[:, DOWN]) - sp.kronecker_product(I[:, DOWN], I[:, UP])) / sp.sqrt(2)
P_DETERMINANT = OMEGA * OMEGA.H
P_WEAK = I[:, UP] * I[UP, :] + I[:, DOWN] * I[DOWN, :]
STOCK_PAIRS = tuple(product(range(len(LOADS)), repeat=2))
CODE_PAIRS = tuple(product(CODE, repeat=2))


def collar_reduction(coin_parity):
    """Reduce the actual write columns on a sign-even d=±2 collar."""
    collar = {(coin, contrast): sp.Rational(coin_parity ** coin, 2)
              for coin in (0, 1) for contrast in (-2, 2)}
    assert sum(c**2 for c in collar.values()) == 1
    assert all(collar[(coin, -d)] == c for (coin, d), c in collar.items())
    code_index = {word: i for i, word in enumerate(CODE_PAIRS)}
    coefficients = sp.zeros(DIM**2, len(STOCK_PAIRS))
    for col, stocks in enumerate(STOCK_PAIRS):
        for (coin, contrast, left, right), amplitude in charged_write(*stocks).items():
            if (coin, contrast) in collar and (left, right) in code_index:
                coefficients[code_index[(left, right)], col] += amplitude * collar[(coin, contrast)]

    double_plus = sp.zeros(len(STOCK_PAIRS), 1)
    for stocks in ((VACANT, DOUBLE), (DOUBLE, VACANT)):
        double_plus[STOCK_PAIRS.index(stocks)] = 1 / sp.sqrt(2)
    assert coefficients == (OMEGA * double_plus.H if coin_parity == 1 else sp.zeros(DIM**2, len(STOCK_PAIRS)))
    if coin_parity == 1:
        # In this case the projected W column has full norm, so W carries
        # double_plus wholly into this collar tensor the determinant.
        assert coefficients * double_plus == OMEGA
    blank_reducing_projector = coefficients * coefficients.H
    # In the written complement, G=(I-R')/2 + kappa D^2 is scalar.
    return 4 * KAPPA * (sp.eye(DIM**2) - blank_reducing_projector)


def native_effective_turn():
    bright = collar_reduction(1)
    dark = collar_reduction(-1)
    b_swap_c = sp.SparseMatrix(DIM**3, DIM**3, {
        ((i * DIM + k) * DIM + j, (i * DIM + j) * DIM + k): 1
        for i, j, k in product(range(DIM), repeat=3)
    })
    bc = sp.kronecker_product(I, bright)
    ab = sp.kronecker_product(bright, I)
    ac = b_swap_c * ab * b_swap_c
    embedding = sp.kronecker_product(I, OMEGA)
    assert embedding.H * embedding == I
    # All three local Hamiltonians are active. The determinant at bc is
    # stationary in its own bright collar, while ab and ac discriminate it.
    target_bright = 8 * KAPPA * I - 2 * KAPPA * P_WEAK
    assert (ab + ac + bc) * embedding == embedding * target_bright
    ab_dark = sp.kronecker_product(dark, I)
    ac_dark = b_swap_c * ab_dark * b_swap_c
    assert (ab_dark + ac_dark + bc) * embedding == embedding * (8 * KAPPA * I)
    duration = sp.pi / (4 * KAPPA)
    visible = target_bright.applyfunc(sp.simplify)
    phase_turn = sp.diag(*(sp.simplify(sp.exp(-sp.I * duration * visible[j, j])) for j in range(DIM)))
    assert phase_turn == I + (sp.I - 1) * P_WEAK
    return phase_turn, duration


def matched_receiver(turns, readout_levels):
    """Complete outcome weights on one stock and its held conjugate reference."""
    level_a, level_b = readout_levels
    arm_a = sp.kronecker_product(I[:, level_a], I[:, level_a])
    arm_b = sp.kronecker_product(I[:, level_b], I[:, level_b])
    source = (arm_a + arm_b) / sp.sqrt(2)
    plus = (arm_a + sp.I * arm_b) / sp.sqrt(2)
    minus = (arm_a - sp.I * arm_b) / sp.sqrt(2)
    table = {}
    for name, channel in turns.items():
        state = sp.kronecker_product(channel, I) * source
        weights = [sp.simplify(abs((effect.H * state)[0])**2) for effect in (plus, minus)]
        rest = sp.simplify((state.H * state)[0] - sum(weights))
        table[name] = dict(zip(("plus", "minus", "other"), (*weights, rest), strict=True))
    assert sum(sum(weights.values()) for weights in table.values()) == 1
    return table


def polarized_control():
    """Supply an oriented arrow and keep both complementary marker records."""
    pair_operator = sp.eye(DIM**2) + (sp.I - 1) * P_DETERMINANT
    launch = sp.kronecker_product(I, I[:, UP])
    turns = {str(CODE[k]): sp.kronecker_product(I, I[k, :]) * pair_operator * launch for k in range(DIM)}
    assert sum((k.H * k for k in turns.values()), sp.zeros(DIM)).applyfunc(sp.simplify) == I
    records = matched_receiver(turns, (UP, DOWN))
    assert records[str(WEAK_UP)] == {"plus": sp.Rational(5, 8), "minus": sp.Rational(1, 8), "other": 0}
    assert records[str(WEAK_DOWN)] == {"plus": 0, "minus": 0, "other": sp.Rational(1, 4)}
    assert all(sum(weight.values()) == 0 for k, weight in records.items() if int(k) < WEAK_UP)
    return records


def run():
    assert all(edge in CELL_SEAMS for edge in ((0, 1), (0, 5), (1, 5), CLOCK_EDGE))
    turn, duration = native_effective_turn()
    bright = matched_receiver({"held": turn}, (0, UP))["held"]
    dark = matched_receiver({"held": I}, (0, UP))["held"]
    assert bright == {"plus": 1, "minus": 0, "other": 0}
    assert dark == {"plus": sp.Rational(1, 2), "minus": sp.Rational(1, 2), "other": 0}
    clocks = {"cosine": (1 + sp.cos(duration)) / 2, "sine": (1 + sp.sin(duration)) / 2}
    joint_records = {}
    for cohort, left in clocks.items():
        location = {"left": left, "right": 1 - left}
        joint_records[cohort] = {
            tag: {r: {q: str(sp.expand(p * weight)) for q, weight in outputs.items()} for r, p in location.items()}
            for tag, outputs in (("bright", bright), ("dark", dark))
        }
        for outputs in (bright, dark):
            assert sp.simplify(sum(p * w for p in location.values() for w in outputs.values())) == 1

    return {
        "triangle": TRIANGLE,
        "clock_edge": CLOCK_EDGE,
        "exposure": str(duration),
        "write_base_columns": len(STOCK_PAIRS),
        "written_two_stock_domain": DIM**2,
        "restored_stock_columns": DIM,
        "bright_turn": [str(turn[i, i]) for i in range(DIM)],
        "dark_turn": ["1"] * DIM,
        "clock_and_phase_probabilities": joint_records,
        "polarized_control_exposure": str(sp.pi / (8 * KAPPA)),
        "polarized_control_all_outcomes": {record: {k: str(v) for k, v in row.items()}
                                            for record, row in polarized_control().items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare exact replay with the frozen receipt")
    args = parser.parse_args()
    records = json.dumps(run(), indent=2) + "\n"
    if args.check:
        assert Path(__file__).with_name("native_witness_records.json").read_text() == records
    else:
        print(records, end="")
