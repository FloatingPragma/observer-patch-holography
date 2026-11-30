"""Which initial energy effects can be inferred after one retained comparison?"""

import json
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..particle_hole.__main__ import branches


PORT = law.PORT_DIMENSION
IDENTITY = np.eye(PORT * PORT)
SWAP = IDENTITY.reshape(PORT, PORT, -1).swapaxes(0, 1).reshape(IDENTITY.shape)
SIGNS = (1, -1)
ORDERS = tuple(product(range(2), repeat=2))
SECTORS = {order: np.kron(law.SECTORS[order[0]], law.SECTORS[order[1]]) for order in ORDERS}
TOL = 3e-12


def blocks():
    """Projectors indexed by the retained sign and total number of marked ports."""
    counts = [sum(proj for order, proj in SECTORS.items() if sum(order) == n) for n in range(3)]
    return {(y, n): (IDENTITY + y * SWAP) @ count / 2
            for y in SIGNS for n, count in enumerate(counts)}


def recovery(edge, sign):
    """A mathematical decoder on the pair delivered with this sign."""
    if sign not in SIGNS:
        raise ValueError("A retained collision has two signs")
    contrast = law.CONTRAST_RANGE[int(sign < 0)]
    u = sum(law.seam_kraus(edge, contrast))
    undo = np.kron(u, u).conj().T
    parity = (IDENTITY + sign * SWAP) / 2
    # For unlike sectors the ordered output is an isometric copy of the
    # entire parity block. For equal sectors the known product turn suffices.
    return tuple((np.sqrt(2) * parity @ proj if a != b else proj) @ undo
                 for (a, b), proj in SECTORS.items())


def check_matrix(actual, expected):
    if actual.shape != expected.shape or not np.isfinite(actual).all():
        raise ValueError("Invalid collision or recovery matrix")
    error = float(np.max(np.abs(actual - expected)))
    if error > TOL:
        raise ArithmeticError(f"Collision factorization residual {error} exceeds {TOL}")
    return error


def verify_contact(edge, instrument):
    """Certify both channel compositions on the full input, including coherences."""
    joint = blocks()
    errors = []
    zero = np.zeros_like(IDENTITY)
    if len(instrument) != len(SIGNS):
        raise ValueError("Both retained signs are required")
    for sign, native in zip(SIGNS, instrument, strict=True):
        decoder = recovery(edge, sign)
        errors.append(check_matrix(sum(r.conj().T @ r for r in decoder), IDENTITY))
        if len(native) != len(ORDERS):
            raise ValueError("Both endpoint sector records are required")
        for order, k in zip(ORDERS, native, strict=True):
            source = joint[sign, sum(order)]
            # Applying the six-block dephasing before the native collision
            # cannot change any joint output or correlate with a spectator.
            errors.append(check_matrix(k @ source, k))
            for seen, r in zip(ORDERS, decoder, strict=True):
                composite = r @ k
                if seen != order:
                    errors.append(check_matrix(composite, zero))
                    continue
                expected = source if order[0] == order[1] else source / np.sqrt(2)
                # An overall phase cancels in this recorded Kraus branch.
                overlap = np.vdot(expected, composite)
                phase = overlap / abs(overlap) if abs(overlap) > 0 else 1
                errors.append(check_matrix(composite, phase * expected))
    return max(errors)


def run():
    joint = blocks()
    check_matrix(sum(joint.values()), IDENTITY)
    for label, proj in joint.items():
        check_matrix(proj.conj().T, proj)
        for other, q in joint.items():
            check_matrix(proj @ q, proj if other == label else np.zeros_like(proj))
    ranks = [[int(np.linalg.matrix_rank(joint[y, n])) for n in range(3)] for y in SIGNS]
    if ranks != [[6, 9, 6], [3, 9, 3]]:
        raise ArithmeticError("Unexpected joint sign and mark-count sectors")
    contacts = sorted(set(law.LABELLING) | {(b, a) for a, b in law.LABELLING})
    if len(contacts) != 60:
        raise ArithmeticError("Expected sixty directed internal bookings")
    results = [{"edge": edge, "largest_entry_residual": verify_contact(edge, branches(edge))}
               for edge in contacts]
    return {"sign_order": SIGNS, "mark_counts": [0, 1, 2], "ranks": ranks,
            "recoverable_hermitian_dimension": sum(r*r for row in ranks for r in row),
            "input_hermitian_dimension": IDENTITY.size, "directed_offers": results}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
