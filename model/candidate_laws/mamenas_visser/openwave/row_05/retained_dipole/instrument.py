"""All service histories and joint terminal probabilities on a registered cell path."""
from functools import cache

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.channel import reference_turn


AXES = np.eye(3)
SPIN = np.array([1j * law.hat(v) for v in AXES])
FIXED_POSITIVE = np.array([1, 1j, 0]) / np.sqrt(2)
ARMS = ("native", "contact_writer", "dipole_standard")


def unit(v):
    return v / np.linalg.norm(v)


def spin_vector(v):
    return np.einsum("i,aij,j->a", v.conj(), SPIN, v).real


def component(v, axes):
    # For spin one the zero projection onto a real axis n is |n><n|.
    zero = abs(axes @ v) ** 2
    signed = axes @ spin_vector(v)
    out = np.column_stack(((1 - zero + signed) / 2, zero, (1 - zero - signed) / 2))
    if out.min() < -1e-12 or np.max(abs(out.sum(axis=1) - 1)) > 2e-12:
        raise ArithmeticError("incomplete ternary spin read")
    return np.maximum(out, 0)


@cache
def turns(edge, sign):
    ops = law.seam_kraus(edge, np.sqrt(2) if sign < 0 else 0.)
    return (ops[0][:3, :3], ops[1][3:, 3:])


@cache
def reader_turn(edge, sign):
    # Calibrate the terminal analyzer independently by the port-coordinate rotation formula.
    return reference_turn(edge, sign < 0)[:3, :3]


def template(path, axis):
    xyz = law.port_vectors()[0]
    r = (xyz[path[-1]] - xyz[path[0]]) / np.linalg.norm(xyz[path[1]] - xyz[path[0]])
    n = unit(r)
    return .25 * (3 * n * (n @ axis) - axis) / np.linalg.norm(r) ** 3


def read_hand(core, frame, standard):
    plus, minus = [abs(np.vdot(frame @ v, core)) ** 2 for v in (standard, standard.conj())]
    if abs(plus + minus - 1) > 2e-12 or min(plus, minus) > 2e-12:
        raise ValueError("the read-and-write control requires an enrolled eigenpolarization")
    return 1 if plus > minus else -1


def branches(path, round_trip, arm, hand, standard):
    """x and y denote retained plus/minus signs. Upper case indicates transfer."""
    if arm not in ARMS or hand not in (-1, 1):
        raise ValueError("unknown instrument")
    sequence = tuple(range(len(path)))
    if round_trip:
        sequence += sequence[-2::-1]
    sites = np.array([standard if hand == 1 else standard.conj(),
                      *(unit(law.port_vectors()[1][i]) for i in path[1:])], complex)
    axis = spin_vector(standard)
    field = template(path, axis)
    _, frame_field = np.linalg.eigh(1j * law.hat(unit(field)))
    distant = len(path) - 1
    outcomes = []

    def record(word, pos, stocks, frame, weight):
        has_moved = any(c.isupper() for c in word)
        if pos == 0:
            location = "home_returned" if has_moved else "home_stayed"
        else:
            location = "remote" if pos == distant else "in_transit"
        fourth_axis = frame @ axis if pos == distant else AXES[2]
        axes = np.vstack((AXES, fourth_axis.real))
        readings = component(stocks[distant], axes)
        if arm == "dipole_standard" and pos == 0:
            measured = read_hand(stocks[pos], frame, standard)
            circular = frame_field[:, 2 if measured > 0 else 0]
            strength = np.linalg.norm(field)
            readings = (1 - strength) * readings + strength * component(circular, axes)
        outcomes.append((word, pos, location, weight, readings))

    def step(index, stocks, frame, word, weight):
        a, b = sequence[index:index + 2]
        for sign, letter in ((1, "x"), (-1, "y")):
            ra, rb = turns((path[a], path[b]), sign)
            marked = ra @ stocks[a]
            host = rb @ stocks[b]
            calibrated = reader_turn((path[a], path[b]), sign) @ frame
            if arm == "contact_writer":
                measured = read_hand(marked, calibrated, standard)
                host = FIXED_POSITIVE if measured == 1 else FIXED_POSITIVE.conj()
            for moved in (False, True):
                output = stocks.copy()
                output[a], output[b] = (host, marked) if moved else (marked, host)
                codes = word + (letter.upper() if moved else letter)
                site = b if moved else a
                probability = weight / 4
                if moved and index + 2 < len(sequence):
                    step(index + 1, output, calibrated, codes, probability)
                else:
                    record(codes, site, output, calibrated, probability)

    step(0, sites, np.eye(3), "", 1.)
    if sum(row[3] for row in outcomes) != 1:
        raise ArithmeticError("lost a retained history")
    return outcomes
