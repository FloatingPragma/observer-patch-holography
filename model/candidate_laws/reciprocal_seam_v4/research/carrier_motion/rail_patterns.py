"""How many linearly independent patterns arrive in the first five visits?"""

import json
from itertools import combinations, combinations_with_replacement, permutations

import numpy as np
from flint import nmod_mat

from .rail_caps import ACTIVE, HERE, decode, digest, read
from .rail_rays import modular

MOD = 1009


def grid(d):
    return np.array(
        [
            np.bincount(x, minlength=9)
            for x in combinations_with_replacement(range(9), d)
        ],
        dtype=np.int64,
    )


def evaluations(d, p=MOD):
    """All d-minors on d+1 dates. Products and their signed sum fit in int64."""
    if not 2 <= d <= 4 or not 2 <= p <= 1200:
        raise ValueError("bounded integer calculation")
    idx = list(ACTIVE)
    K = [decode(a)[idx, idx] for a in read("rail_caps")["responses"][1 : d + 2]]
    # Axes are date, detector and choice of vector.
    values = (np.asarray([modular(k, p) for k in K], dtype=np.int64) @ grid(d).T) % p
    dates = np.array(list(combinations(range(d + 1), d)))
    taps = np.array(list(combinations(range(9), d)))
    Z = np.zeros((len(dates), len(taps), values.shape[-1]), dtype=np.int64)
    for perm in permutations(range(d)):
        w = (-1) ** sum(i > j for i, j in combinations(perm, 2))
        for column, row in enumerate(perm):
            w = w * values[dates[:, None, column], taps[None, :, row]]
        Z += w
    return nmod_mat((Z.reshape(-1, Z.shape[-1]) % p).tolist(), p)


def make():
    proof = {}
    for d in (2, 3, 4):
        matrix = evaluations(d)
        rank = matrix.rank()
        assert rank == matrix.ncols()
        proof[str(d)] = {
            "visits": d + 1,
            "minors": matrix.nrows(),
            "homogeneous_dimension": matrix.ncols(),
            "rank": rank,
        }
    return {
        "scope": "2a. Distinct linear detector patterns from one nonzero fixed pulse on the nine active channels. Common recorded visit indices and fixed injective readout. Exact on the registered signed means.",
        "source": read("rail_caps")["source"],
        "inputs": {"rail_caps.json": digest(HERE / "rail_caps.json")},
        "receiver_indices": list(ACTIVE),
        "modulus": MOD,
        "grid": "All nonnegative integer vectors of length nine summing to the minor degree",
        "lower_bounds": proof,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
