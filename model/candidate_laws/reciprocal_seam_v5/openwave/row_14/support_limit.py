"""Two preparations with identical local and delayed banks. Columns factor rho=XX*."""

import json

import numpy as np

from . import cross_lines as c

FRACTION = 0.1


def charge_bins(g, x):
    q = np.repeat(np.asarray(c.local.u.profile.v5.Q)[g.data[0][:, 5]], 5)
    return [x * (q == k)[:, None] for k in c.local.ORDER]


def read(reg, g, x):
    """Direct probabilities for the nine outcomes and eight delayed cuts, then holds."""
    a, b, closed, d = [g.layer(k) for k in c.local.LAYERS]
    opened = g.layer(reg["layers"][2])
    guard = np.repeat(g.data[3][:, 7] == 3, 5)
    last = np.repeat(g.data[3][:, 8] == 3, 5)

    def weight(z):
        return float(np.vdot(z, z).real)

    train = [weight(z) for y in charge_bins(g, x) for z in charge_bins(g, b @ (a @ y))]
    for n in range(c.STOPS[-1] + 1):
        pre = b @ (a @ x)
        if n in c.STOPS or n == c.HOLD:
            yes = pre * guard[:, None]
            joint = weight((opened @ yes)[last])
            if n in c.STOPS:
                train.append(joint)
            else:
                held = [weight(yes), joint, weight((closed @ yes)[last])]
        x = d @ (closed @ pre)
    return np.array(train), np.array(held)


def report():
    reg, matrix, target, _, v, g = c.setup()
    ref = np.zeros(16)
    ref[:4] = 0.25
    original = matrix @ ref
    copied = np.hstack(charge_bins(g, v / 2))
    raw, hold = read(reg, g, copied)

    # Use only the eight delayed training probabilities to correct the copy.
    block = matrix[9:, 8:]
    step = np.linalg.solve(block, FRACTION * (original - raw)[9:])
    change = (step[:4] + 1j * step[4:]).reshape(2, 2)
    protected = np.eye(4, dtype=complex) * ((1 - FRACTION) / 4)
    protected[:2, 2:] = change
    protected[2:, :2] = change.conj().T

    # Re-evaluate the altered supported component without the decoder.
    part = v @ np.linalg.cholesky(protected)
    train, held = read(reg, g, part)
    return {
        "manifest": reg["manifest"],
        "copy_alone_shift": (raw - original).tolist(),
        "cross_min": float(np.linalg.svd(block, compute_uv=False)[-1]),
        "correction_norm": float(np.linalg.norm(change, 2)),
        "positive_floor": float(np.linalg.eigvalsh(protected)[0]),
        "trace": float(
            np.linalg.norm(part) ** 2 + FRACTION * np.linalg.norm(copied) ** 2
        ),
        "leak": float(FRACTION * (1 - np.linalg.norm(v.conj().T @ copied) ** 2)),
        "training_shift": (train + FRACTION * raw - original).tolist(),
        "held_shift": (held + FRACTION * hold - target[:3] @ ref).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
