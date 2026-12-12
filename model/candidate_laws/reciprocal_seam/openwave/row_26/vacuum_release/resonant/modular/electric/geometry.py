"""Direct c2–c5 calibration on the fully enrolled Level 4 chart."""

from fractions import Fraction
from math import sqrt
from scipy.linalg import eigh

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from ....sphere import KAPPA, Survey
from ...shell import sources
from .......electric import CHARGE_THIRDS, swap_term
from .witness import PAIRS, require, inputs


def geometry():
    data = inputs()
    s = Survey(4)
    ch = s.full
    require(KAPPA == 18 and len(s.g) == 5120 and ch.faces == 2562, "chart")
    require(set(s.g[0]) == {3, 256, 1024}, "spectator ports")
    edge = ch.index[0, 256]
    require(
        sorted(ch.areas[j] for j, _ in ch.sides[edge]) == [Fraction(5, 6), 1],
        "incident faces",
    )
    a, b = np.asarray(ch.seams).T
    n = len(a)
    D = coo_matrix(
        (np.tile((1, -1), n), (np.c_[a, b].ravel(), np.repeat(np.arange(n), 2))),
        shape=(len(s.g), n),
    ).tocsr()
    w = np.zeros(n)
    w[[ch.index[0, 3], ch.index[0, 1024]]] = 1
    require(
        np.array_equal(w + np.eye(1, n, edge)[0], D.getrow(0).toarray()[0]),
        "Gauss orientation",
    )
    words = list(sources())
    cols = [i for pair in PAIRS.values() for i in pair]
    rhs = np.zeros((len(s.g), 1 + len(cols)))
    rhs[0, 0], rhs[256, 0] = 1, -1
    for k, i in enumerate(cols, 1):
        for u, x in words[i].items():
            rhs[u, k] = CHARGE_THIRDS[x]
    pot = spsolve((D @ D.T)[1:, 1:].tocsc(), rhs[1:])
    E = D.T @ np.vstack([np.zeros(rhs.shape[1]), pot])
    require(np.max(abs(D @ E - rhs)) < 1e-10, "minimum field divergence")
    resistance = E[edge, 0]
    means = w @ E[:, 1:]
    for k, (q, (i, j)) in enumerate(PAIRS.items()):
        swap = swap_term(words[i].get(0, 0), words[i].get(256, 0))
        require(swap.flux == q and words[j].get(0, 0) == swap.left, "signed exchange")
        require(
            abs(means[2 * k + 1] - means[2 * k] - q * (1 - resistance)) < 1e-10,
            "off-contact mean",
        )
    rr, cc, sign = zip(
        *[(i, j, z) for j, col in enumerate(ch.curl) for i, z in col.items()]
    )
    C = coo_matrix((sign, (rr, cc)), shape=(n, ch.faces)).tocsr()
    require((D @ C).nnz == 0, "face closure")
    a = np.sqrt(np.asarray(ch.areas, dtype=float))
    lam, U = eigh((C.T @ C).toarray() / a[:, None] / a[None, :])
    require(abs(lam[0]) < 1e-10 < lam[1] and lam[-1] < 9, "stiffness")
    lam = lam[1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    d = C[edge].toarray()[0] / a
    require(abs(d @ d - 11 / 5) < 1e-11, "face weights")
    u2 = (d @ U[:, 1:]) ** 2 / lam
    require(abs(u2.sum() - (1 - resistance)) < 1e-10, "transverse projection")
    require(abs(u2 @ lam - d @ d) < 1e-10, "raw modes")
    require(
        abs(u2 @ (1 / omega) - data["calibration"]["kernel"][0]) < 1e-9,
        "visibility calibration",
    )
    variance = KAPPA / 2 * u2 @ (lam / omega)
    return dict(
        resistance=float(resistance),
        sigma=float(sqrt(variance)),
        means={str(q): means[2 * i : 2 * i + 2].tolist() for i, q in enumerate(PAIRS)},
    )


if __name__ == "__main__":
    import argparse
    import json
    from .witness import HERE, result, matches

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    observed = result(inputs(), geometry())
    if args.verify:
        require(
            matches(observed, json.loads((HERE / "readings.json").read_text())),
            "receipt differs",
        )
        print("Verified the c5 spectator bound")
    else:
        print(json.dumps(observed, indent=2, allow_nan=False))
