"""Reconstruct the sky bound, directed deliveries and measured travel controls."""

from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import pdist, squareform

from . import directions, aperture

HERE = Path(__file__).parent


def test_angular():
    data = json.loads((HERE / "aperture.json").read_bytes())
    basis, D, _, _, _ = aperture.sky.calibration(3, True)
    assert np.linalg.eigvalsh(D.T @ D).min() > 24.59**2
    with np.load(HERE / "angles.npz") as raw:
        assert len(raw.files) == 25
        for key in raw.files:
            for t, x in enumerate(raw[key], 198):
                y = ((4 * x[:, 0] + 9 * x[:, 1]) / 30) @ basis
                c = np.linalg.solve(D.T @ D, D.T @ y)
                resid = np.linalg.norm(y - D @ c) ** 2 * 300 / 97
                # Positive constant fits exist, so the set bounded above is nonempty.
                constant = (D[:, 0] @ y) / (D[:, 0] @ D[:, 0])
                assert constant > 0
                assert np.linalg.norm(y - D[:, 0] * constant) ** 2 * 300 / 97 < 54
                high = (
                    c[0]
                    + sum(
                        np.linalg.norm(c[i * i : (i + 1) ** 2]) * np.sqrt(2 * i + 1)
                        for i in range(1, 5)
                    )
                    + 5 * np.sqrt((95 - resid) * 97 / 300) / 24.59
                )
                stored = data["cases"][key][str(t)]
                np.testing.assert_allclose(resid, stored["residual"], rtol=1e-8)
                assert stored["upper"] < high < 2.14
                assert 16.41 / np.sqrt(high) > 11
    assert 11 * 0.388956 > 4


def test_forecasts():
    histories = json.loads((HERE / "inboxes.json").read_bytes())
    known = json.loads((HERE / "directions.json").read_bytes())
    faces = directions.routes.rec.sphere.sphere(3)
    xyz = directions.routes.sky.round_chart(faces).xyz
    n = xyz[faces].sum(1)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    pairs = directions.routes.rec.sphere.adjacency(faces.tolist())
    for key, h in histories.items():
        homes = h["homes"]
        D = np.asarray(h["delays"])
        for i, a in enumerate(homes):
            r = h["seals"][i]
            assert a == r["receiver"] and r["last_repair"] == h["labels"]
            assert r["active_sha256"] == h["seals"][0]["active_sha256"]
            live = {a: 0}
            front = {a}
            for k in range(1, D.max() + 1):
                front = {b for j in front for b in pairs[j]} - live.keys()
                live.update(dict.fromkeys(front, k))
            assert [live[u] for u in homes] == h["delays"][i]
            rows = known["cases"][key]["receivers"][str(a)]
            use = np.arange(len(homes)) != i
            d = D[i, use]
            targets = n[np.array(homes)[use]]
            for method, V in (
                ("raw", targets),
                ("relative", targets - n[a]),
                ("plane", np.cross(targets, n[a])),
            ):
                # Cross product gives a rotation of the tangent projection.
                q = V * (d / np.linalg.norm(V, axis=1))[:, None]
                dif = np.abs(pdist(q) - squareform(D[np.ix_(use, use)]))
                assert (dif > 1).sum() == rows[method]["miss"]
                np.testing.assert_allclose(
                    [dif.max(), dif.mean()],
                    [rows[method]["maximum"], rows[method]["mean"]],
                    atol=1e-12,
                )
        if key == "L3-1804":
            for a, b in ((494, 506), (494, 500), (500, 506)):
                assert D[homes.index(a), homes.index(b)] == 4
                dots = xyz[faces[a]] @ xyz[faces[b]].T
                assert np.min(dots) > 1 - 0.48**2 / 2
            assert 4 + 15 * 0.48**2 < 9
