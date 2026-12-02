"""Compare terminal instruments on weak stocks delivered by a strict repeat booking."""

import argparse
import json
from itertools import product

import numpy as np


I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
PAULIS = (I, X, Y, Z)
SINGLET = np.array([0, 1, -1, 0]) / np.sqrt(2)
LEFT = (Z, X)
RIGHT = (-(Z + X) / np.sqrt(2), -(Z - X) / np.sqrt(2))
CHSH = np.array([[1, 1], [1, -1]])


def check_close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-13, rtol=0, equal_nan=False)


def strict_output(weights):
    """Conditional output after a signed double/vacancy write and a Pauli channel."""
    p = np.asarray(weights)
    if p.shape != (4,) or p.dtype.kind not in "iuf" or not np.isfinite(p).all() or np.any(p < 0):
        raise ValueError("Four nonnegative finite Pauli probabilities are required")
    check_close(p.sum(), 1)
    states = [np.kron(I, turn) @ SINGLET for turn in PAULIS]
    return sum(weight * np.outer(v, v.conj()) for weight, v in zip(p, states, strict=True))


def booked_readouts(pair, rho):
    """Whole-stock exchanges carry each polarization factor along its observed route."""
    routes = pair.routes
    if (type(pair.cut) is not int or pair.cut not in (8, 9, 10)
            or pair.loads not in ((0, 2), (2, 0)) or len(routes) != 2
            or any(len(path) != 4 or any(type(owner) is not int or owner < 0 for owner in path)
                   or any(a == b for a, b in zip(path, path[1:])) for path in routes)):
        raise ValueError("A signed strict write and three booked transfers are required")
    owners = tuple(path[0] for path in routes)
    if owners[0] >= owners[1]:
        raise ValueError("Formation owners must be in ascending order")
    # Store density in ascending address order; exchange the tensor factors
    # whenever that order reverses. This applies also to an asymmetric input.
    swap = np.eye(4)[[0, 2, 1, 3]]
    for next_owners in zip(*[p[1:] for p in routes], strict=True):
        if next_owners[0] == next_owners[1]:
            raise ValueError("A matching cannot put both stocks at the same owner")
        if (owners[0] < owners[1]) != (next_owners[0] < next_owners[1]):
            rho = swap @ rho @ swap.T
        owners = next_owners
    # The two menus are booked by the route of their respective source stock.
    if owners[0] > owners[1]:
        rho = swap @ rho @ swap.T
    return tilted(rho, 1.)


def _validate_pair(rho):
    if rho.shape != (4, 4) or not np.isfinite(rho).all():
        raise ValueError("A finite two-qubit density matrix is required")
    check_close(rho, rho.conj().T)
    check_close(np.trace(rho), 1)
    if np.linalg.eigvalsh(rho)[0] < -2e-13:
        raise ValueError("Negative incident probability")


def observe(rho, left, right, efficiency=1.):
    """Two independent local detector effects per axis, with explicit no-click bins."""
    _validate_pair(rho)
    if not np.isfinite(efficiency) or not 0 <= efficiency <= 1:
        raise ValueError("Detector efficiency must lie between zero and one")
    effects = []
    for analyzer in (left, right):
        check_close(analyzer, analyzer.conj().T)
        check_close(analyzer @ analyzer, I)
        effects.append([efficiency * (I + s * analyzer) / 2 for s in (1, -1)]
                       + [(1 - efficiency) * I])
    bank = np.array([[np.trace(rho @ np.kron(a, b)) for b in effects[1]] for a in effects[0]])
    check_close(bank.imag, 0)
    if bank.real.min() < -2e-13:
        raise ValueError("Negative joint reading")
    bank = np.maximum(bank.real, 0)
    check_close(bank.sum(), 1)
    return bank


def cartesian(rho):
    """Read errors on three independently trusted matched Pauli axes."""
    errors = [float(np.trace(observe(rho, a, a)[:2, :2])) for a in (X, Y, Z)]
    ex, ey, ez = errors
    fidelities = np.array([1 - (ex + ey + ez) / 2,
                           (ey + ez - ex) / 2, (ex + ez - ey) / 2, (ex + ey - ez) / 2])
    # These are the populations of the four Bell projectors for any two qubits.
    for p, turn in zip(fidelities, PAULIS, strict=True):
        v = np.kron(I, turn) @ SINGLET
        check_close(v.conj() @ rho @ v, p)
    return errors, fidelities


def tilted(rho, efficiency, right_axes=RIGHT):
    """Four independent setting pairs, scored with every missed click assigned plus."""
    banks = np.stack([observe(rho, a, b, efficiency) for a, b in product(LEFT, right_axes)])
    banks = banks.reshape(2, 2, 3, 3)
    signs = np.array([1, -1, 1])
    correlations = signs @ banks @ signs
    # The complete local records cannot reveal the remote setting.
    check_close(banks[:, 0].sum(axis=-1), banks[:, 1].sum(axis=-1))
    check_close(banks[0].sum(axis=-2), banks[1].sum(axis=-2))
    return banks, float(np.sum(CHSH * correlations))


def search():
    cases = {name: p for name, p in zip(("identity", "X", "Y", "Z"), np.eye(4), strict=True)}
    cases.update(dephase_Z=[.5, 0, 0, .5], uniform=[.25]*4)
    results = {}
    for name, weights in cases.items():
        rho = strict_output(weights)
        errors, populations = cartesian(rho)
        check_close(populations, weights)
        trials = []
        for efficiency in (0., .75, .875, 1.):
            banks, score = tilted(rho, efficiency)
            predicted = 2*np.sqrt(2)*(1-errors[0]-errors[2])
            check_close(score, efficiency**2 * predicted + 2*(1-efficiency)**2)
            trials.append({"efficiency": efficiency, "score": score, "joint_signs_plus_minus_miss": banks.tolist()})
        results[name] = {"same_sign_X_Y_Z": errors, "trials": trials}
    return results


def single_rotation():
    """Best singlet score with signed Cartesian axes and just one further direction."""
    # Fourth label denotes the same free unit direction n at either end.
    # Each singlet score has the form k + v.n, since n.n = 1.
    axes = np.vstack([np.eye(4), -np.eye(4)])
    best = 0.
    for a0, a1, b0, b1 in product(axes, repeat=4):
        u, v = a0 + a1, a0 - a1
        constant = u @ b0 + v @ b1
        linear = u[3]*b0[:3] + b0[3]*u[:3] + v[3]*b1[:3] + b1[3]*v[:3]
        score = -constant + np.linalg.norm(linear)
        best = max(best, float(score))
    banks, measured = tilted(strict_output([1, 0, 0, 0]), 1., (-Z, RIGHT[1]))
    check_close(best, measured)
    return {"best_score": best, "joint_signs_plus_minus_miss": banks.tolist(),
            "independent_efficiency_threshold": 4 / (2 + best)}


def local_analyzer():
    """Best Cartesian simulation of one tilted click and an explicit local gate control."""
    # A randomized read of the X or Z sign on one incident stock.
    target = (I + (Z - X)/np.sqrt(2)) / 2
    randomized = ((I + Z) / 2 + (I - X) / 2) / 2
    distance = float(np.linalg.norm(target-randomized, ord=2))
    # The target Bloch vector n is a unit witness. For every allowed Cartesian
    # effect its projection on n is at most 1/sqrt(2), even allowing both
    # constant outcomes. The balanced effect above attains the dual bound.
    bases = [np.zeros((2, 2)), I] + [(I+s*a)/2 for a in (X, Y, Z) for s in (-1, 1)]
    projection = max(float(np.trace((2*target-I) @ e).real) for e in bases)
    check_close(distance, (1-projection)/2)
    # Orient the measured Z and X frames and supply the principal square
    # root of their quarter-turn as a changed instrument on the weak stock.
    quarter = (I - 1j*Y)/np.sqrt(2)
    half = (I + quarter)/np.sqrt(2+np.sqrt(2))
    check_close(half.conj().T @ half, I)
    check_close(half @ half, quarter)
    check_close(quarter @ Z @ quarter.conj().T, X)
    compiled = (-half @ Z @ half.conj().T, -half.conj().T @ Z @ half)
    check_close(compiled, RIGHT)
    _, score = tilted(strict_output([1, 0, 0, 0]), 1., compiled)
    return {"minimum_worst_input_click_error": distance, "spin_rotation_then_Z_score": score}


def on_pilot():
    """Attach the changed readers to the endpoints fixed by the public booking trace."""
    from ..replay.pair_enrollment import pilot_roster

    counts, pairs = pilot_roster()
    if counts["strict"] != len(pairs):
        raise ValueError("A strict formation is missing from the roster")
    # A full-stock swap permutes tensor factors. The pair stays in formation
    # order on the two traced routes, including when their owner ordinals cross.
    rho = strict_output([1, 0, 0, 0])
    predictions = []
    for pair in pairs:
        banks, score = booked_readouts(pair, rho)
        predictions.append({"loads": pair.loads, "formation_cut": pair.cut,
                            "ordered_detector_owners": pair.destinations, "score": score,
                            "joint_signs_plus_minus_miss": banks.tolist()})
    endpoints = [list(pair.destinations) for pair in pairs]
    if len(set(owner for pair in endpoints for owner in pair)) != 2 * len(pairs):
        raise ValueError("A final detector cannot receive two enrolled stocks")
    return {"appointments": counts, "per_enrolled_pair": predictions,
            "records": "calculated on an enlarged analyzer menu"}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--pilot", action="store_true", help="replay the deposited pilot and attach the analyzers")
    args = cli.parse_args()
    result = on_pilot() if args.pilot else {"sources": search(), "one_added_direction": single_rotation(),
                                             "local_analyzer": local_analyzer()}
    print(json.dumps(result, indent=2, allow_nan=False))
