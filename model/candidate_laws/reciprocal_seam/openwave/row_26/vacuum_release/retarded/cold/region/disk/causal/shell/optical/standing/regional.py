"""Modular response of the standing radiation ensemble, including the flux centre."""

import json
import argparse
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, ctx
from ..... import read as disk
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.standing import (
    modes as m,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation import (
    flight as flight,
)

HERE = Path(__file__).parent
CUTS = (8, 12, 16, 20, 24, 32)
PERIOD = flight.PERIOD
PREC = 245


def entropy(X, Y, Q, P):
    """Covariance shift Q Q^T and P P^T, including the displaced flux label."""
    count = P.nrows()
    add = arb_mat([[1] * count])
    centre = add * P
    v = Y * add.transpose()
    variance = (add * v)[0, 0]
    marginal = (centre * centre.transpose())[0, 0] / (2 * variance)
    residual = P - v * centre / variance
    g = arb_mat(residual.tolist()[:-1])
    U, V, q = disk.local(X, Y, Q)
    vals, L, R = (U * V).eig(left=True, right=True)
    response = L * ((q * q.transpose()) * V + U * (g * g.transpose())) * R
    price = arb(0)
    for i, z in enumerate(vals):
        assert z.imag.contains(0) and z.real > arb(1) / 4
        t = 2 * z.real.sqrt()
        assert response[i, i].imag.contains(0)
        price += response[i, i].real * ((t + 1) / (t - 1)).log() / t
    assert price.rel_accuracy_bits() > 45 and marginal.rel_accuracy_bits() > 45
    return float(price), float(marginal)


def cut(R, blank):
    rings = disk.axes(R)
    xy = np.array([o[0] for o in rings])
    sizes = np.array([len(o) for o in rings])[:, None]
    lam, w, _, _ = m.modes()
    B = m.profiles(xy) * np.sqrt(w / m.KAPPA)
    Q = arb_mat((B * np.sqrt(1 / lam - 1 / 36)).tolist())
    P = arb_mat((sizes * B).tolist())
    X, Y = disk.blocks(rings, blank)
    canonical, marginal = entropy(X, Y, Q, P)
    radius = np.sqrt(sizes.sum() * np.sqrt(3) / (2 * np.pi))
    return dict(
        cut=R,
        faces=int(sizes.sum()),
        radius=radius,
        canonical=canonical,
        flux=marginal,
        slope=canonical + marginal,
    )


def run():
    with ctx.workdps(PREC):
        blank = disk.kernels(PERIOD, max(CUTS))
        return [cut(R, blank) for R in CUTS]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows = run()
    if parser.parse_args().verify:
        flight.verify(rows, json.loads((HERE / "entropy.json").read_text()))
        print("Verified standing radiation disk entropies")
    else:
        print(json.dumps(rows, indent=2, allow_nan=False))
