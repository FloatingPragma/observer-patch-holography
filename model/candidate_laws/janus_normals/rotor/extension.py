"""Exact feasibility certificate for two successive comparisons about different axes."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from .. import law, settings
from . import search, service

HERE = Path(__file__).parent
PORTS = law.PORTS
OPP = law.network.opp


@cache
def native():
    return search.verify_menu(search.projections())


@cache
def turn(p, v):
    return search.projections() @ np.array(service.odd(p, v))


def target(p, b, v):
    """Five times the two-turn numerator. Subtract the native turn by -144 degrees."""
    w = v
    for _ in range(3):
        w = service.ends(p, service.odd(p, w))[1]
    if v == p:
        dot5 = (5, 0)
    elif v == OPP[p]:
        dot5 = (-5, 0)
    else:
        d = law.network.side(p, v)
        dot5 = (-d, 2*d)
    return 2*search.multiply(np.array(dot5)[:, None], turn(b, p), np.multiply) - 5*turn(b, w)


def small(matrix):
    """Multiply a table by the small-bin probability 2 - phi."""
    a, b = matrix
    return np.array([2*a-b, b-a])


def columns():
    table = search.projections()
    one = small(table)
    two = small(one)
    return np.stack((two, one-two, table-2*one+two), axis=2).reshape(24, 45)


def certificate():
    """Find one finite program per reference pair and input axis. Check in integers."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    width = np.repeat([5, 10, 5], 15)
    matrix = columns()
    for b in (1, 2):
        for v in law.AXES:
            goal = target(0, b, v).reshape(24)
            result = milp(-np.tile(law.SIGN[v], 3), integrality=np.ones(45),
                          bounds=Bounds(-width, width),
                          constraints=LinearConstraint(matrix, goal, goal))
            if not result.success:
                raise RuntimeError(result.message)
            code = result.x.round().astype(int)
            assert np.array_equal(matrix@code, goal) and (abs(code) <= width).all()
            yield [b, v, code.reshape(3, 15).tolist()]


@cache
def programs():
    rows = json.loads((HERE/"programs.json").read_text())
    output = {}
    for b, v, blocks in rows:
        code = np.array(blocks)
        if code.shape != (3, 15) or code.dtype.kind != "i":
            raise ValueError("Non-integer program")
        if not (abs(code) <= np.array([5, 10, 5])[:, None]).all():
            raise ValueError("Out of range")
        if not np.array_equal(columns()@code.reshape(45), target(0, b, v).reshape(24)):
            raise ValueError("Incorrect comparison")
        output[b, v] = code
    assert len(rows) == len(output) == 12
    return output


@cache
def alignment(p, b):
    """Move the private normal to the same chart as the input and both references."""
    image = settings.alignment(p, b)
    moved = np.array(law.SIGN)[image].T
    lookup = {tuple(sign*row): (j, sign) for j, row in enumerate(moved) for sign in (-1, 1)}
    lines, signs = zip(*(lookup[tuple(col)] for col in np.array(law.SIGN).T), strict=True)
    return image, list(lines), list(signs)


@cache
def program(p, b, v):
    if b in (p, OPP[p]):
        w = service.ends(p, service.odd(p, v))[1] if b == p else v
        return np.array([5, 10, 5])[:, None]*law.SIGN[w]
    image, lines, signs = alignment(p, b)
    j = image[v]
    a = min(j, OPP[j])
    row = programs()[image[b], a]
    return (1 if j == a else -1)*row[:, lines]*signs


def verify():
    # One extra bin draw cannot suffice even with arbitrary rational sign means.
    witness = target(0, 1, 9)[:, 8]
    assert tuple(witness) == (11, 33)
    table = search.projections()
    first = small(table)
    both = np.hstack((first[:, 8], (table-first)[:, 8]))
    assert np.abs(both[0]+2*both[1]).sum() == 15
    assert witness[0]+2*witness[1] > 5*15
    matrix = columns()
    for p in PORTS:
        for b in PORTS:
            for v in PORTS:
                code = program(p, b, v)
                if not np.array_equal(matrix@code.flatten(), target(p, b, v).flatten()):
                    raise ValueError((p, b, v))
    return len(PORTS)**3


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--search"]:
        print("[\n"+",\n".join(json.dumps(row, separators=(",", ":")) for row in certificate())+"\n]")
    else:
        print("Verified triples:", verify())
