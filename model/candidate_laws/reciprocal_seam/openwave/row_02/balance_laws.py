"""Classify additive material and written-collar energies on every native primary write."""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .herald import require


PORTS = range(len(LOADS))
ORDER = tuple(product(PORTS, repeat=2))
COLLARS = tuple(product(range(2), range(-2, 3)))
IDENTITY = np.eye(len(LOADS), dtype=np.int64)
LOAD = np.diag(LOADS)


def write_blocks():
    """Split W by retained collar. A whole block has one common positive amplitude scale."""
    blocks = {m: np.zeros((len(ORDER), len(ORDER)), dtype=np.int64) for m in COLLARS}
    for column, (left, right) in enumerate(ORDER):
        for (coin, contrast, a, b), amplitude in charged_write(left, right).items():
            require(contrast == LOADS[left] - LOADS[right], "Wrong contrast on a native write")
            require(LOADS[a]+LOADS[b] == LOADS[left]+LOADS[right], "A branch changed total load")
            scale = sp.S.Half if abs(contrast) == 2 else sp.sqrt(2)/2
            sign = amplitude / scale
            require(sign in (-1, 1), "Unsupported written amplitude")
            blocks[coin, contrast][ORDER.index((a, b)), column] = int(sign)
    # Check the blank isometry, keeping the amplitudes' squared denominators exact.
    gram = sum((b.T @ b) * (1 if abs(d) == 2 else 2) for (_, d), b in blocks.items())
    require(np.array_equal(gram, 4*np.eye(len(ORDER))), "Write on blank collars is not isometric")
    return blocks


def transfer_units(coin, contrast):
    """Signed load transported from the first site to the second in this retained branch."""
    odd = abs(contrast) % 2
    return (contrast + odd)//2 - coin*odd


def residuals(blocks, left, right, costs):
    pair = np.kron(left, IDENTITY) + np.kron(IDENTITY, right)
    return np.stack([pair @ b - b @ pair + costs.get(m, 0)*b for m, b in blocks.items()])


def port_basis(skew):
    # A real symmetric matrix and i times a real antisymmetric matrix span every Hermitian H.
    if not skew:
        for a in PORTS:
            yield np.diag(IDENTITY[a])
    for a, b in combinations(PORTS, 2):
        h = np.zeros_like(IDENTITY)
        h[a, b], h[b, a] = 1, -1 if skew else 1
        yield h


def constraint_rank(blocks, skew):
    zero = np.zeros_like(IDENTITY)
    columns = []
    for h in port_basis(skew):
        columns.extend((residuals(blocks, h, zero, {}), residuals(blocks, zero, h, {})))
    if not skew:
        for collar in COLLARS:
            columns.append(residuals(blocks, zero, zero, {collar: 1}))
    equations = np.stack(columns, axis=-1).reshape(-1, len(columns))
    # Only small integer coefficients enter this array. SymPy eliminates distinct rows over Q.
    equations = np.unique(equations[np.any(equations != 0, axis=1)], axis=0)
    return len(columns), sp.Matrix(equations).rank()


def physical_blocks():
    return ((VACANT,), tuple(i for i in PORTS if LOADS[i] == 1 and i not in (WEAK_UP, WEAK_DOWN)),
            (WEAK_UP, WEAK_DOWN), (DOUBLE,))


def solution_basis(skew):
    zero = np.zeros_like(IDENTITY)
    groups = physical_blocks()
    for h in port_basis(skew):
        if any(h[i, j] for group in groups for i in group for j in PORTS if j not in group):
            continue
        k = h[VACANT, VACANT] + h[DOUBLE, DOUBLE] - h[WEAK_UP, WEAK_UP] - h[WEAK_DOWN, WEAK_DOWN]
        yield h, h, {m: k for m in COLLARS if abs(m[1]) == 2}
    if not skew:
        # Choose the second address as the common reference for the two site offsets.
        yield IDENTITY, zero, {}
        yield LOAD, zero, {m: transfer_units(*m) for m in COLLARS}


def classify(blocks):
    ranks = {}
    for skew in (False, True):
        columns, rank = constraint_rank(blocks, skew)
        solutions = []
        for left, right, costs in solution_basis(skew):
            require(not np.any(residuals(blocks, left, right, costs)), "An advertised balance fails")
            solutions.append([*left.flat, *right.flat, *(costs.get(m, 0) for m in COLLARS)])
        dim = len(solutions)
        require(dim == columns-rank == sp.Matrix(solutions).rank(), "Solution basis is incomplete")
        ranks["imaginary_skew" if skew else "real_symmetric_and_collar"] = {
            "unknowns": columns, "constraint_rank": rank, "dimension": dim}
    return ranks


def controls(blocks):
    # The coin is fair for EVERY coherent blank input. Opposite prices cancel in the mean.
    zero = np.zeros_like(IDENTITY)
    prices = {(c, d): (-1)**c for c, d in COLLARS}
    mean = sum(prices[c, d] * (1 if abs(d) == 2 else 2) * (b.T @ b)
               for (c, d), b in blocks.items())
    require(not np.any(mean) and np.any(residuals(blocks, zero, zero, prices)),
            "The mean-only control did not distinguish sharp conservation")
    require(np.array_equal(sum((1 if abs(d) == 2 else 2) * prices[c, d]**2 * (b.T @ b)
                               for (c, d), b in blocks.items()), 4*np.eye(len(ORDER))),
            "Wrong coin cost variance")
    weak_split = np.diag([0, 0, 0, 0, -1, 1, 0])
    require(not np.any(residuals(blocks, weak_split, weak_split, {})), "Common weak splitting failed")
    unequal = residuals(blocks, weak_split, zero, {})
    # At (down, vacancy) the two coins route a full stock differently. A single coin price
    # cannot balance both weak labels in a transferred unit. This also follows from the rank.
    require(np.any(unequal), "A one-site weak splitting escaped the conserved-work test")
    return {"coin_prices": [1, -1], "coin_cost_mean_each_input": 0, "coin_cost_variance_each_input": 1}


def work_menu(blocks):
    """Use two costs to reconstruct all ten; reject a changed held-out branch."""
    design = sp.Matrix([[int(abs(d) == 2), transfer_units(c, d)] for c, d in COLLARS])
    calibration = [COLLARS.index((0, 1)), COLLARS.index((0, 2))]
    decoder = design * design[calibration, :].inv()
    # Check every direction of the classified real basis, including the stock-only balances.
    for _, _, prices in solution_basis(False):
        readings = sp.Matrix([prices.get(m, 0) for m in COLLARS])
        require(decoder * readings[calibration, :] == readings, "A held-out collar price differs")
    # In assigned units, choose one strict cost and a spatially nonuniform load price.
    # Change just the held-out inverse-direction strict reading.
    h = np.diag([0, 2, 2, 2, 1, 3, 5])
    readings = decoder * sp.Matrix([3, 4])
    costs = dict(zip(COLLARS, map(int, readings), strict=True))
    require(not np.any(residuals(blocks, h+3*LOAD, h, costs)), "Spatial price control failed")
    costs[1, -2] += 1
    altered = sp.Matrix([costs[m] for m in COLLARS])
    require(design.row_join(altered).rank() == 3, "The changed reading admits another price assignment")
    return {"calibration_coin_contrast": [[0, 1], [0, 2]],
            "readings_coin_contrast": [list(m) for m in COLLARS],
            "coefficients_on_calibration_readings": [list(map(int, row)) for row in decoder.tolist()]}


def examples(blocks):
    # An assigned work unit. Both ledgers have the same strict collar and same weak-flip work.
    h = np.diag([0, 2, 2, 2, 1, 3, 5])
    result = []
    for mu in (0, 2):
        common = h + mu*LOAD
        collar = {m: 1 for m in COLLARS if abs(m[1]) == 2}
        require(not np.any(residuals(blocks, common, common, collar)), "Load-shifted ledger fails")
        upper, lower = (int(common[i, i]-common[VACANT, VACANT]) for i in (WEAK_UP, WEAK_DOWN))
        double = int(common[DOUBLE, DOUBLE]-common[VACANT, VACANT])
        require(2*lower == double-1+(lower-upper), "Reconstruction with calibrated double gap fails")
        result.append({"load_offset": mu, "upper_minus_vacancy": upper, "lower_minus_vacancy": lower,
                       "double_minus_vacancy": double, "strict_collar_cost": 1,
                       "work_for_upper_to_lower": lower-upper})
    return result


def run():
    blocks = write_blocks()
    return {"input_stocks": len(ORDER), "retained_coin_contrast_sectors": len(blocks),
            "two_endpoint_balance": classify(blocks), "mean_only_control": controls(blocks),
            "written_work_prediction": work_menu(blocks),
            "competing_assignments_same_closed_load_work": examples(blocks)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if args.verify:
        stored = Path(__file__).with_name("balance-laws.json")
        require(result == stored.read_text(encoding="utf-8"), "Additive balance receipt differs")
        print("Verified the complete two-site additive balance family and its work controls.")
    else:
        print(result, end="")
