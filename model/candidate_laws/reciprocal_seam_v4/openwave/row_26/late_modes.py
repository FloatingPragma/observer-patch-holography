"""Which unseen cosine block can the third and fourth flag returns resolve?"""

import json
from pathlib import Path

import numpy as np

from . import visible_modes as v

OUT = Path(__file__).with_suffix(".json")


def records():
    """Real flag returns for the reference at 0, 5, 10, 15 and 20 writes."""
    w, flags, rows = v.prepare()
    (a, b), _, d = v.n.preparation()
    rho = np.asarray((a + 1j * b) / d, complex) @ np.linalg.inv(w.T @ w) / 42
    psi = w @ np.linalg.cholesky(rho)
    probe = flags[:8] * psi
    raw = []
    for stop in range(5):
        target = (flags[:8] * psi).reshape(8, -1)
        raw.append((probe.reshape(8, -1).conj() @ target.T).real / 2)
        if stop < 4:
            psi, probe = v.play(psi, rows), v.play(probe, rows)
    return np.array(raw)


def power_moments(raw):
    g, c, d, e, f = (raw + raw.transpose(0, 2, 1)) / 2
    return np.array([g, c, (g + d) / 2, (e + 3 * c) / 4, (f + 4 * d + 3 * g) / 8])


def extension(a, y, b):
    t = np.block([[a, y], [y, b]])
    spectrum = np.linalg.eigvalsh(t)
    return t, [float(spectrum.min()), float(spectrum.max())]


def predictions(raw):
    moments = power_moments(raw)
    gram = np.block([[moments[i + j] for j in range(3)] for i in range(3)])
    transform = np.linalg.inv(np.linalg.cholesky(moments[0]))
    _, a, j, k, m = transform @ moments @ transform.T
    eig, u = np.linalg.eigh(j - a @ a)
    assert eig[0] > 0
    y = (u * np.sqrt(eig)) @ u.T
    yi = np.linalg.inv(y)
    identity = np.eye(8)
    options = []
    for z in (-0.1, 0.1):
        t, bounds = extension(a, y, z * identity)
        third = (4 * np.linalg.matrix_power(t, 3) - 3 * t)[:8, :8]
        options.append(dict(z=z, bounds=bounds, third_trace=float(third.trace())))
    b = yi @ (k - a @ j - j @ a + a @ a @ a) @ yi
    t, bounds = extension(a, y, b)
    m4 = np.linalg.matrix_power(t, 4)[:8, :8]
    return dict(
        through_two=options,
        through_three=dict(
            bounds=bounds, fourth_trace=float((8 * m4 - 8 * j + identity).trace())
        ),
        native_traces=(transform @ raw @ transform.T).trace(axis1=1, axis2=2).tolist(),
        fourth_power_gap=np.linalg.eigvalsh(m - m4).tolist(),
        gram_min=float(np.linalg.eigvalsh(gram)[0]),
    )


def report():
    raw = records()
    registry = json.loads(v.n.OUT.read_bytes())
    return dict(
        release=registry["release"],
        manifest_sha256=registry["manifest_sha256"],
        holders=registry["holders"],
        order=v.n.LABELS[:8],
        continuing_marks=[0, 5, 10, 15, 20],
        late_mismatch=np.round(4 * (1 - raw[3:]) / 9, 10).tolist(),
        **predictions(raw),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
