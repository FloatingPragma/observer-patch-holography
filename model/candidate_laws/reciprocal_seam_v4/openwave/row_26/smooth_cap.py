"""Stationary positive additions to the first three Level 3 field modes."""

from hashlib import sha256
import json

import numpy as np

from . import cap_mix as cm


def prices(g):
    """One extra occupation. Kinetic at faces, potential shared at seam ends."""
    v = g["axes"][:, :3]
    c = g["curl"]
    b = c / np.sqrt(g["area"])
    assert set(np.unique(abs(c).sum(1))) == {0, 2}
    grad = (b @ v) / np.sqrt(g["eigenvalues"][:3])
    e = (v**2 + abs(c.T) @ (grad**2) / 2) * g["omega"][:3] / 2
    np.testing.assert_allclose(e.sum(0), g["omega"][:3], rtol=0, atol=2e-13)
    return e


def read():
    src, g, r, _, _ = cm.chart_data()
    raw = cm.OUT.read_bytes()
    prev = json.loads(raw)
    assert src == prev["source"]
    e = prices(g)
    w = g["omega"][:3]
    scale = 2 * np.pi * np.sqrt(2 / np.mean(w**2))
    caps = []
    for row in prev["caps"]:
        a = row["angle"]
        ids = np.flatnonzero(r < a)
        assert ids.tolist() == row["faces"]
        m = cm.cap(g, ids)
        cols = np.stack(np.split(m, 2, axis=1))[:, :, :3]
        slopes = np.array([[cm.slope(m, d)[:2] for d in u.T] for u in cols]).sum(0)
        s, z = slopes.T
        bounds = max(r[ids]), min(r[r >= a])
        probes = []
        for t in (bounds[0], a, bounds[1]):
            fields = scale * ((np.cos(r[ids]) - np.cos(t)) @ e[ids]) / np.sin(t)
            uniform = scale * w.mean() * (1 - np.cos(t)) ** 2 / (4 * np.sin(t))
            probes.append(
                dict(
                    angle=float(t),
                    triplet_over_uniform=float(s.mean() / uniform),
                    triplet_over_faces=float(s.mean() / fields.mean()),
                    predicted_slow_ratio=float(fields[0] / fields.mean()),
                )
            )
        caps.append(
            dict(
                faces=ids.tolist(),
                slopes=s.tolist(),
                central=z.tolist(),
                slow_ratio=float(s[0] / s.mean()),
                endpoints_and_nominal=probes,
            )
        )
    return dict(
        source=src,
        cap_mix_sha256=sha256(raw).hexdigest(),
        prices=w.tolist(),
        scale=float(scale),
        local_prices={str(i): e[i].tolist() for i in caps[-1]["faces"]},
        caps=caps,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
