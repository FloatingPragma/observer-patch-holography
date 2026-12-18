"""An exact instrument design for material work on twenty occupation bits."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np

from ..occupation import CHARGE


# First ten bits remove ordinary occupations, last ten add their opposites.
SIGNED = np.r_[-CHARGE, CHARGE]
I, J = np.triu_indices(20, k=1)


def monomials(words):
    return np.column_stack((words, words[:, I]*words[:, J]))


def challenges():
    """Each arm has even parity. The two charges must match modulo thirteen."""
    blocks = []
    for weight in (2, 4, 6):
        indices = np.array(list(combinations(range(20), weight)))
        bits = np.zeros((len(indices), 20), dtype=np.int64)
        bits[np.arange(len(bits))[:, None], indices] = 1
        blocks.append(bits)
    words = np.vstack(blocks)
    q = words @ SIGNED
    for residue in (0, -3, 3):
        rows = words[(q-residue) % 13 == 0]
        if residue:
            base = rows[0]
            rows = rows[1:]
        else:
            base = np.zeros(20, dtype=np.int64)
        yield base, rows


def independent(matrix):
    """Select the first independent rows modulo a small prime."""
    basis = {}
    for i, row in enumerate(matrix):
        v = row
        for k in sorted(basis):
            if v[k]:
                v = (v-v[k]*basis[k]) % 7919
        if v.any():
            k = np.flatnonzero(v)[0]
            basis[k] = (v*pow(int(v[k]), -1, 7919)) % 7919
            yield i
            if len(basis) == matrix.shape[1]:
                return


@dataclass(frozen=True)
class Design:
    before: np.ndarray
    after: np.ndarray
    numerator: np.ndarray
    denominator: int


@lru_cache(maxsize=1)
def design():
    """Numerical pivoting is unnecessary. Verify the rational inverse by integer products."""
    left, right = zip(*[(np.tile(u, (len(v), 1)), v) for u, v in challenges()], strict=True)
    before, after = np.vstack(left), np.vstack(right)
    table = monomials(after)-monomials(before)
    keep = list(independent(table))
    matrix = table[keep]
    if matrix.shape != (210, 210):
        raise ArithmeticError("The chosen settings do not resolve every coefficient")
    denominator = 2184
    numerator = np.rint(denominator*np.linalg.inv(matrix)).astype(np.int64)
    if (np.max(abs(numerator)) > 100000
            or not np.array_equal(numerator @ matrix, denominator*np.eye(210, dtype=int))):
        raise ArithmeticError("No exact work reconstruction")
    outputs = [before[keep], after[keep], numerator]
    for x in outputs:
        x.flags.writeable = False
    return Design(*outputs, denominator)
