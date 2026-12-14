"""A finite balance of the full field cost from terminal comparisons at one contact."""

import json

import numpy as np

from . import sphere_field as sf
from .vacuum import G, H, J, KAPPA


def local(out, stop, after):
    """Squared quadratures of the observed link and faces. Field action unit one."""
    c = out["curl"]
    a = out["area"]
    s = out["active_index"]
    sides = np.flatnonzero(c[s])
    assert sides.tolist() == [40, 41]
    u = out["axes"]
    k = out["eigenvalues"]
    nu = out["omega"]
    d = out["active_sample"]
    # Modal coordinates followed by terminal lower-at-87 indicator. The last
    # term restores the longitudinal part of the write, absent from the faces.
    b = u * np.sqrt(a[:, None])
    raw = np.column_stack([b * (H * k / 2), b, np.zeros(len(b))])
    link = np.r_[d, np.zeros_like(d), J / np.sqrt(KAPPA) * (1 - d @ (d / k))]
    r = np.column_stack([b[sides] * k, np.zeros_like(b[sides]), np.zeros(2)])
    if after:
        link -= H * (c[s, sides] / a[sides]) @ raw[sides]
        r -= H * ((c[:, sides].T @ c) / a) @ raw
    # Resolve the difference of the two unit-area faces. Their sum evolves freely.
    np.testing.assert_allclose(a[sides], 1, atol=1e-14, rtol=0)
    direction = c[s, sides] / np.sqrt(2)
    half = H * (direction @ r) / 2
    probes = np.vstack(
        [link, direction @ raw[sides] + (1 if after else -1) * half, half]
    )
    projected = probes[:, :-1] @ out["transform"][stop]
    projected[:, -1] += probes[:, -1]
    vacuum = (probes[:, :-1] ** 2) @ np.r_[1 / (2 * nu), nu / 2]
    mean = out["mean"][stop] @ projected.T
    mean[:, 0] += out["background"][s] / np.sqrt(KAPPA)
    correction = np.einsum(
        "ij,ajk,ik->ai", projected, out["cov_change"][stop], projected
    )
    return vacuum + correction + mean**2


def compare(out):
    transverse = sf.field_energy(out).sum(axis=2)
    p = out["mean"][:, :, -1]
    s = out["active_index"]
    d = out["active_sample"]
    alpha = (
        J**2 * (1 - d @ (d / out["eigenvalues"])) + 2 * J * out["background"][s]
    ) / (2 * KAPPA)
    angle = G * (1 - out["exchange"])
    before = np.stack([local(out, t, False) for t in range(sf.STEPS)])
    after = np.stack([local(out, t + 1, True) for t in range(sf.STEPS)])
    change = after - before
    front = (change[:, :, 1] - change[:, :, 2]) / 2
    inferred = change[:, :, 0] / 2 + front - alpha * np.diff(p, axis=0)
    residual = H * np.diff(transverse + alpha * p, axis=0) + np.diff(angle, axis=0)
    return dict(
        tip=p,
        odd=(1 - out["exchange"]) / 2,
        before=before,
        after=after,
        local=inferred,
        full=np.diff(transverse, axis=0),
        remainder=residual,
        faces=H * front,
        static_per_tip=alpha,
    )


def read(out):
    values = compare(out)
    sides = np.flatnonzero(out["curl"][out["active_index"]])
    signed = out["curl"][out["active_index"], sides]
    near = np.flatnonzero(signed @ (out["curl"][:, sides].T @ out["curl"]))
    return dict(
        source=sf.sphere_input.read(),
        cutoff=sf.CAP,
        arms=list(sf.ARMS),
        neighbours=near.tolist(),
        unit="1e-10",
        values={
            key: np.rint(v * 1e10).astype(np.int64).tolist()
            for key, v in values.items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(read(sf.export()), indent=2))
