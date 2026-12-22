"""A retained-number projection on a two-corner integrated half-edge instrument."""

import json
import numpy as np
from scipy.special import ndtr
from numpy.polynomial.hermite import hermgauss

D = 4
BINS = [-np.inf, -2, -1, 0, 1, 2, np.inf]
ENERGY = np.add.outer(np.arange(D), np.arange(D)).ravel()


def _basis(x):
    """First four Hermite wave functions divided by the ground wave function."""
    return np.stack(
        [
            np.ones_like(x),
            np.sqrt(2) * x,
            (2 * x * x - 1) / np.sqrt(2),
            (2 * x**3 - 3 * x) / np.sqrt(3),
        ],
        axis=-1,
    )


def _instrument(order):
    """Integrate y analytically, then the common coordinate and two difference coordinates."""
    v, w = hermgauss(order)
    z, a = hermgauss(8)
    x1 = (z + v[:, None]) / np.sqrt(2)
    x2 = (z - v[:, None]) / np.sqrt(2)
    basis = (_basis(x1)[..., :, None] * _basis(x2)[..., None, :]).reshape(
        order, 8, D * D
    )
    kernel = np.einsum("tzi,tzj,z->tij", basis, basis, a) * (w / np.pi)[:, None, None]
    np.testing.assert_allclose(kernel.sum(axis=0), np.eye(D**2), atol=2e-13)
    f = np.sqrt(2) * v
    strength = 1 / 6
    centre = (f[:, None] + f) / 2
    whole = np.exp(
        -strength * (f[:, None] - f) ** 2 / 4
        - 1j * strength * (f[:, None] ** 2 - f**2) / 2
    )
    cdf = ndtr((np.asarray(BINS)[:, None, None] - centre) * np.sqrt(2 * strength))
    sym = whole * np.diff(cdf, axis=0)
    # Biab = projected outgoing matrix ab on number-pair input i, for bin B.
    kept = np.einsum("tai,Bts,sbi->Biab", kernel, sym, kernel, optimize=True)
    total = np.einsum("tii,Btt->Bi", kernel, sym).real
    lost = total - kept.trace(axis1=-2, axis2=-1).real
    if lost.min() < -1e-12 or np.linalg.eigvalsh(kept).min() < -1e-12:
        raise ArithmeticError("positivity lost")
    reset = np.zeros_like(kept)
    reset[..., 0, 0] = lost
    np.testing.assert_allclose(total.sum(axis=0), 1, atol=1e-12, rtol=0)
    return np.stack((kept, reset))


def _blocks(gate, p):
    # Axes J, flag, bin, post-gate quantum row and column.
    return np.einsum(
        "ji,fBiab->jfBab", np.eye(2 * D - 1)[ENERGY].T * p, gate, optimize=True
    )


def _score(output, reference):
    """Quantum relative entropy of a direct sum of subnormalized blocks."""
    vals, vecs = np.linalg.eigh(reference)
    weights = np.diagonal(
        vecs.conj().swapaxes(-2, -1) @ output @ vecs, axis1=-2, axis2=-1
    ).real
    eig = np.linalg.eigvalsh(output)
    return float(
        (eig * np.log(eig.clip(1e-15))).sum()
        - (weights * np.log(vals.clip(1e-15))).sum()
    )


def audit():
    gate = _instrument(40)
    err = float(np.abs(gate - _instrument(28)).max())
    if err > 1e-11:
        raise ArithmeticError("increase quadrature order")
    hot = np.exp2(-ENERGY / 2)
    source = np.exp2(-ENERGY.astype(float))
    scale = hot.sum() / source.sum()
    hot /= hot.sum()
    source /= source.sum()
    prior, target = (_blocks(gate, p) for p in (hot, source))
    factor = scale * np.exp2(-np.arange(2 * D - 1) / 2)
    difference = float(abs(target - factor[:, None, None, None, None] * prior).max())
    np.testing.assert_allclose(difference, 0, atol=1e-12)
    # Move weight from single excitations of either site to equal parts zero and two.
    direction = np.array([1.0, -2.0, 1.0, 0.0])
    ground = np.eye(D)[0]
    perturb = (np.outer(direction, ground) + np.outer(ground, direction)).ravel()

    def scores(p):
        if np.min(p) < 0:
            raise ArithmeticError("negative input probability")
        for site in (0, 1):
            np.testing.assert_allclose(
                p.reshape(D, D).sum(axis=site) @ np.arange(D), 11 / 15
            )
        out = _blocks(gate, p)
        return dict(
            kept_J=_score(out, prior), erased_J=_score(out.sum(0), prior.sum(0))
        )

    base = scores(source)
    np.testing.assert_allclose(
        base["kept_J"], source @ np.log(source / hot), atol=1e-11, rtol=0
    )
    positive = scores(source + 0.0002 * perturb)
    negative = scores(source - 0.0002 * perturb)
    if not (
        positive["kept_J"] > base["kept_J"]
        and negative["kept_J"] > base["kept_J"]
        and positive["erased_J"] < base["erased_J"] < negative["erased_J"]
    ):
        raise ArithmeticError("the erased-header comparison failed")
    return dict(
        quadrature_error_estimate=err,
        proportionality_error=difference,
        flag_bin_probabilities=target.trace(axis1=-2, axis2=-1).real.sum(0).tolist(),
        hot_flag_bin_probabilities=prior.trace(axis1=-2, axis2=-1).real.sum(0).tolist(),
        target=base,
        positive=positive,
        negative=negative,
    )


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False, indent=2))
