"""A coherent vacancy gap measures an electric price across a matching change."""

from collections import Counter

import numpy as np

from ...research.free_records.box import cli
from ...research.tie_code.study import Q, signed
from ..local_energy import binding

START = 347
LENGTHS = (12, 113)
SQUARES = (1, 4, 16)


def wiring(info):
    rows = []
    for d in (0, *LENGTHS):
        x = START - d
        contacts = []
        for i, layer in enumerate(info["layers"][:3]):
            local = sorted(j - x for j in layer if -1 <= j - x <= 5)
            contacts.append(local)
            if i < 2:
                assert local == [[1, 3], [0, 2, 4]][i]
        rows.append(
            dict(gap=d, first=x, owners=info["sites"][x : x + 6], layers=contacts)
        )
    assert rows[0]["layers"][2] == [-1, 5]
    return rows


def phase(cost, n=1):
    return np.sin(n * np.asarray(LENGTHS) * cost / 216) ** 2


def forecast(weights):
    square = sum(k * w for k, w in weights.items())
    return dict(
        weights={str(k): w for k, w in sorted(weights.items())},
        square=square,
        added_work=(np.asarray(LENGTHS) * square / 18).tolist(),
        odd=[
            sum(phase(k, n) * w for k, w in weights.items()).tolist() for n in (0, 1, 2)
        ],
    )


def read(mounted=False):
    info = binding.apparatus(mounted)
    routes = wiring(info)
    arms = {}
    for p, name in enumerate(("N", "P")):
        freq = Counter()
        for w, a in signed(p).items():
            charge = sum(Q[label] for label in w[:6])
            assert charge + sum(Q[label] for label in (*w[6:], 4 + p)) == 0
            freq[charge**2] += a * a
        assert freq == {1: 6480, 4 if not p else 16: 1296}
        arms[name] = forecast({k: w / 7776 for k, w in freq.items()})
    arms["quartet"] = forecast({9: 1.0})
    arms["neutral"] = forecast({0: 1.0})
    matrix = np.array([[1, *phase(k)] for k in SQUARES]).T
    price = np.linalg.solve(matrix.T, SQUARES)
    assert abs(np.linalg.det(matrix)) > 0.26
    for label in ("N", "P"):
        x = arms[label]
        assert abs(price @ [1, *x["odd"][1]] - x["square"]) < 1e-13
    return dict(
        release=info["release"],
        manifest=info["manifest_sha256"],
        routes=routes,
        cut=info["sites"][START + 5 : START + 7],
        arms=arms,
        response=matrix.tolist(),
        square_coefficients=price.tolist(),
        error_gain=float(abs(price[1:]).sum()),
    )


if __name__ == "__main__":
    cli(read, __file__)
