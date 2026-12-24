"""Cross-check the signed setting experiment without making any new observations."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm

from ...chime import ports
from ...unison_loom import balance
from .. import clock
from . import active, direction, hands, larger, records


def expansion(v, port, bra, slots):
    """Multiply three Laurent polynomials and autocorrelate the amplitudes."""
    powers = np.array(list(product(range(-1, 2), repeat=3)))
    a = v[:, None, :]
    for j in range(3):
        P, Q = ports.P[port[:, j]], ports.Q[port[:, j]]
        gate = np.stack((Q, np.eye(5) - P - Q, P), axis=1)
        a = np.einsum("nhij,nkj->nkhi", gate, a).reshape(len(v), -1, 5)
    amp = np.einsum("nj,nkj->nk", bra, a)
    dif = (powers[:, None, :] - powers[None, :, :]).reshape(-1, 3)
    coeff = (amp[:, :, None] * amp[:, None, :].conj()).reshape(len(v), -1)
    k = np.array(list(product(range(-2, 3), repeat=3)))[62:]
    f = np.zeros((len(v), 63), complex)
    for perm in np.unique(port, axis=0):
        if sorted(perm) != [0, 1, 5]:
            raise ValueError("port alphabet")
        select = np.all(port == perm, axis=1)
        freq = dif if slots else dif[:, np.argsort(perm)]
        f[select] = coeff[select] @ np.all(freq[:, None, :] == k, axis=2)
    f[:, 1:] *= 2
    return k, f


def chart(row, slots):
    """A left inverse to the six first harmonics of the conditional response."""
    v, port, _, bra, bits = row
    k, f = expansion(v, port, bra, slots)
    x, k2, a, _ = direction.data((*row[:-1], np.ones_like(bits)), slots)
    np.testing.assert_array_equal(k, k2)
    alt = a * np.exp(-1j * x @ k.T)
    alt[:, 0] -= 1e-8
    mismatch = np.abs(f - alt / (1 - 2e-8)).max()
    if mismatch > 1e-11:
        raise ValueError("Fourier comparison")
    F = np.column_stack((f.real, -f[:, 1:].imag))
    first = np.flatnonzero(np.abs(k).sum(axis=1) == 1)
    axes = np.eye(125)[np.r_[first, first + 62]]
    L = axes @ np.linalg.pinv(F, rcond=1e-9)
    op = np.linalg.norm(L, 2)
    residual = np.linalg.norm(L @ F - axes)
    # Also allow a perturbation of 1e-9 in every real Fourier coefficient.
    loss = (residual + op * np.sqrt(F.size) * 1e-9) * np.linalg.norm(k)
    lower = (2 / np.pi - loss) / op
    if lower <= 0:
        raise ValueError("no stable inverse")
    return dict(
        rank=int(np.linalg.matrix_rank(F, tol=1e-9)),
        norm=float(op),
        difference=float(mismatch),
        residual=float(residual),
        lower=float(lower),
    )


def check_means(row, slots):
    v, port, y, bra, bits = row
    x, k, a, observed = direction.data(row, slots)
    axes = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, -3], [-4, 1, 2]], float)
    axes /= np.linalg.norm(axes, axis=1, keepdims=True)
    expected = direction.average(x, k, a, axes.T)
    z, w = roots_hermitenorm(64)
    w /= np.sqrt(2 * np.pi)
    direct = np.empty_like(expected)
    blind = []
    for col, n in enumerate(axes):
        normal = (
            np.broadcast_to(n, y.shape)
            if slots
            else n[np.argsort(np.argsort(port, axis=1), axis=1)]
        )
        t = (y * normal).sum(1, keepdims=True)
        projection = y - normal * t
        # A null predictor with access only to the plane.
        base = hands.probability(v, port, projection, bra)
        target = hands.smooth(np.where(bits, base, 1 - base))
        avg = np.zeros(len(x))
        for i in range(0, len(x), 64):
            s = slice(i, i + 64)
            varied = projection[s] + z[:, None, None] * normal[s]

            def prob(q):
                p = hands.probability(v[s], port[s], q, bra[s])
                return w @ hands.smooth(np.where(bits[s], p, 1 - p))

            direct[s, col] = prob(varied)
            blind_input = varied - normal[s] * (normal[s] * varied).sum(
                -1, keepdims=True
            )
            avg[s] = prob(blind_input)
        blind.append(abs(np.log(target / avg).sum()))
    diff = abs(expected - direct).max()
    if diff > 1e-11 or max(blind) > 1e-8:
        raise ValueError("quadrature failed")
    return dict(
        max_error=float(diff),
        blind=float(max(blind)),
        minimum=float(np.min(np.log(observed[:, None] / direct).sum(0))),
    )


def check_paths(info, tape, signs):
    """Change all selected settings at once in the forecast only."""
    result = []

    def capture(t, i, y, v, port, x, bra, answer):
        contacts, _ = balance.endpoints(info)
        changed = (tape["lo"] - tape["hi"])[: active.WIDTH].copy()
        changed[t[:, None], contacts[i]] *= -1
        n = len(changed)
        alt = clock.design(dict(info, passes=n), changed, (signs[:n] != 0).astype(int))
        pred = np.full(n * len(contacts), np.nan)
        pred[(alt["write"] - 1) * len(contacts) + alt["receiver"]] = clock.chance(
            alt, clock.LOW, clock.RHO * clock.LOW
        )
        local = hands.probability(v, port, -x, bra)
        np.testing.assert_allclose(local, pred[y], rtol=0, atol=1e-8)
        result.append(((v, port, x, bra, answer > 0), float(max(abs(local - pred[y])))))

    active.inspect(info, tape, signs, calibration=capture)
    return result[0]


def run(root):
    report = {}
    reference = json.loads((records.HERE / "direction.json").read_bytes())
    for key in larger.KEYS:
        info, tape, signs, _ = larger.read(root, "spindle", key)
        row, error = check_paths(info, tape, signs)
        report[key] = dict(n=len(row[0]), path_error=error)
        for name in ("slots", "ports"):
            values = check_means(row, name == "slots")
            if values["minimum"] < reference["cases"][key][name]["lower"]:
                raise ArithmeticError("direction check")
            report[key][name] = {**values, **chart(row, name == "slots")}
        print(key, report[key], flush=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    out = run(p.parse_args().root)
    (records.HERE / "audit.json").write_text(
        json.dumps(out, indent=1, allow_nan=False) + "\n"
    )
