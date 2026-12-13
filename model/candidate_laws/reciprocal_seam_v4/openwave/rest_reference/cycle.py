"""Test the complete space of field-quadratic sweep prices on the seven holders."""

from itertools import combinations
import numpy as np
from scipy.linalg import expm, schur

from . import force as f
from ..row_13.reader import rank_check, PREC

OFFSETS = (-1, 0, 1, 2)
X = np.arange(-3, 4)


def frame():
    basis = np.eye(7)
    return np.stack(
        [
            *basis,
            *(
                (basis[i] + z * basis[j]) / np.sqrt(2)
                for i, j in combinations(range(7), 2)
                for z in (1, 1j)
            ),
        ]
    )


def zero():
    return abs(frame().conj() @ frame().T) ** 2


def total(u):
    h = np.diag(2 * u * X / 27)
    arms = []
    for parity in (0, 1):
        b = np.diff(np.eye(7), axis=0)[parity::2]
        arms.append(h + np.pi / 4 * (b.T @ b))
    return arms


def sweep(chart, u):
    release = f.apparatus(chart, u)
    v = np.stack([release(x, 2) for x in np.eye(7)], axis=1)
    # Remove the common price at the middle location.
    return v * np.exp(12j * (4 + u * u) / 108)


def measurements(step):
    p = frame()
    return np.rint(PREC * abs(p.conj() @ step @ p.T) ** 2).astype(np.int64)


def matrix(bank):
    if len(bank) != len(OFFSETS):
        raise ValueError("Four fields required")
    out = []
    for u, raw in zip(OFFSETS, bank, strict=True):
        a = np.array(raw)
        if (
            a.shape != (49, 49)
            or a.dtype != np.int64
            or np.min(a) < 0
            or np.max(a) > PREC
        ):
            raise ValueError("Invalid probability bank")
        diff = (a - np.rint(PREC * zero()).astype(np.int64)).T
        out.append(np.kron([1, u, u * u], np.delete(diff, 6, axis=1)))
    return np.vstack(out)


def certificate(bank):
    a = matrix(bank)
    # A change accurate to 2e-8 gives each design entry error <= 8e-8.
    rank_check(a, 24000, 12500000)
    return float(np.linalg.svd(a / PREC, compute_uv=False)[-1])


def generator(step):
    # Same fixed chart for all |u|<=3, continuous from the balanced path.
    z, v = schur(step, output="complex")
    w = (-np.angle(np.diag(z)) + np.pi / 2) % (2 * np.pi) - np.pi / 2
    h = (v * w) @ v.conj().T
    np.testing.assert_allclose(expm(-1j * h), step, atol=1e-12, rtol=0)
    return h


def calibrate(chart, u):
    m = sweep(chart, u)
    h = generator(m)
    # Each of the 49 measured input means defines the full Hermitian
    # comparison. The joint readout may use a calibrated mode analyser.
    p = frame()
    means = np.einsum("ni,ij,nj->n", p.conj(), h, p).real
    return m, h, means


def flight(m, h, k, u, t):
    v = np.ones(7) / np.sqrt(7)
    y = np.linalg.matrix_power(m, t) @ v
    probs = abs(y) ** 2

    # Read the same terminal preparations with three different analysers.
    def mean(a, psi):
        return float(np.vdot(psi, a @ psi).real)

    def change(a):
        return mean(a, y) - mean(a, v)

    bare = np.diag((4 * u / 27) * X)
    residual = h - k - bare
    delta = change(k)
    spent = -change(bare)
    correction = change(residual)
    assert abs(delta - spent + correction) < 1e-12
    return dict(
        sweeps=t,
        locations=probs.tolist(),
        free_gain=delta,
        electric_loss=spent,
        shift_in_remainder=correction,
        whole_drift=change(h),
    )


def read(mounted=False):
    chart = f.wiring(mounted)
    base = generator(sweep(chart, 0))
    banks = []
    control = []
    runs = []
    for u in OFFSETS:
        m, h, means = calibrate(chart, u)
        banks.append(measurements(m).tolist())
        a, b = total(u)
        np.testing.assert_allclose(m, expm(-1j * b) @ expm(-1j * a), atol=2e-13, rtol=0)
        both = a + b
        altered = expm(-1j * both)
        control.append(measurements(altered))
        runs.append(
            dict(
                offset=u,
                phase_means=means.tolist(),
                sharp_0_to_4=[float(abs(q[4, 0]) ** 2) for q in (m, altered)],
                observations=[flight(m, h, base, u, t) for t in (1, 2, 5)],
            )
        )
    minimum = certificate(banks)
    alt_min = float(np.linalg.svd(matrix(control) / PREC, compute_uv=False)[-1])
    assert alt_min < 1e-9
    assert min(r["sharp_0_to_4"][1] for r in runs) > 1e-7
    # For a balanced uniform source, compare actual charge displacement
    # with a stationary-line measurement after a single and double sweep.
    w = runs[2]["observations"]
    assert w[0]["free_gain"] > 1.2 * w[0]["electric_loss"]
    assert w[1]["free_gain"] < 1.03 * w[1]["electric_loss"]
    return dict(
        **chart,
        bank_scale=PREC,
        banks=banks,
        minimum_singular=minimum,
        simultaneous_min=alt_min,
        trials=runs,
    )


if __name__ == "__main__":
    f.cli(read, __file__)
