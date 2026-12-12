"""Reproduce the charge and field devices on the enrolled Level 1 chart."""

from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.sparse.csgraph import connected_components

from ..closed_field_work import measure
from . import echo

COLLIDER = "9d8143583b5748c2acca5dfbf967dfc91ce5c706"
SOURCES = {
    "sphere_light/chart.py": "e7618db6212496e389b8352f61e2d0efadc8f529148687348c99cf1047787b7f",
    "sphere_light/light.py": "83de7597c8430b83ea5b318255454fcf602e94d2fa5b7fe1d8b3213a2d7644df",
    "sphere_vacuum/vacuum.py": "0d299c60734863fafb998c94d4ac4011ebfb38befb2102b2d9221bcd400d4bac",
}
PARKED = (11, 75, 76, 77)
H = 1 / 3


@dataclass
class Bench:
    event: dict
    sites: list
    links: list
    frequencies: np.ndarray
    omega: np.ndarray
    divergence: np.ndarray
    longitudinal: np.ndarray

    def energies(self, neutral):
        if neutral not in PARKED:
            raise ValueError("The partner must be at one of the four parked seats.")
        charges = -3 * np.eye(self.divergence.shape[0])[self.sites]
        charges[:, [k for k in PARKED if k != neutral]] = 1
        electric = charges @ self.longitudinal.T
        np.testing.assert_allclose(electric @ self.divergence.T, charges, atol=1e-12)
        return (electric**2).sum(axis=1) / 36


def source(archive, collider):
    if not __debug__:
        raise RuntimeError("The upstream release reader needs assertions enabled.")
    root = Path(collider).resolve() / "science"
    for path, digest in SOURCES.items():
        if sha256((root / path).read_text(encoding="utf-8").encode()).hexdigest() != digest:
            raise ValueError(f"Different Collider source at {path}")
    old_path = sys.path.copy()
    previous = {key: sys.modules.pop(key, None) for key in ("chart", "light", "vacuum")}
    sys.path[:0] = [str(root/"sphere_light"), str(root/"sphere_vacuum")]
    try:
        import chart
        import light
        import vacuum
    finally:
        sys.path[:] = old_path
        for key, module in previous.items():
            if module is None:
                sys.modules.pop(key, None)
            else:
                sys.modules[key] = module
    for package, path in zip((chart, light, vacuum), SOURCES, strict=True):
        if Path(package.__file__).resolve() != (root/path).resolve():
            raise ValueError("Another Collider version was already loaded.")
    wiring, event = measure.source(Path(archive))
    if event["archive_sha256"] != "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e":
        raise ValueError("Unexpected Level 1 replay.")
    mesh = chart.build(wiring)
    boundary = mesh.C.toarray()
    d = np.zeros((mesh.owners, mesh.S))
    d[mesh.seam_a, np.arange(mesh.S)] = 1
    d[mesh.seam_b, np.arange(mesh.S)] = -1
    np.testing.assert_array_equal(d @ boundary, 0)
    inv = np.linalg.pinv(d)
    vac = vacuum.Vacuum(boundary.T @ boundary, mesh.area())
    angles = 2*np.arcsin(H * np.sqrt(vac.w)/2)
    np.testing.assert_allclose(np.sin(angles)/H, vac.omega, atol=1e-12)
    modes = (boundary / np.sqrt(mesh.area())) @ vac.U / np.sqrt(vac.w)
    transverse = np.eye(mesh.S) - inv @ d
    np.testing.assert_allclose(modes @ modes.T, transverse, atol=1e-12)
    q, control = event["measured_shifts_in_thirds"]
    if (q, control) != (3, 0):
        raise ValueError("The release does not carry the named charge.")
    z = q * modes / np.sqrt(2 * measure.KAPPA * vac.omega)
    ends = list(zip(mesh.seam_a.tolist(), mesh.seam_b.tolist()))
    theta, occupation = echo.source_law()
    np.testing.assert_allclose(angles, theta, atol=1e-12)
    np.testing.assert_allclose(z[ends.index((10, 13))]**2, occupation, atol=1e-12)

    # Each column is one sharp hop with the longitudinal destination removed.
    # Cross terms check relative kick signs even where a one-link echo cannot.
    electric = q * transverse
    face = np.zeros((mesh.F, mesh.S))
    step = light.Stepper(mesh)
    for n in range(8):
        if n in (0, 1, 4, 7):
            centered = electric - H/2 * (boundary @ face)
            predicted = q * (modes * np.cos(n*angles)) @ modes.T
            np.testing.assert_allclose(centered, predicted, atol=2e-12)
            np.testing.assert_allclose(d @ electric, 0, atol=2e-12)
        step.step(electric, face)

    free = [x for x in range(mesh.owners) if x not in PARKED]
    adjacency = abs(d) @ abs(d.T)
    _, component = connected_components(adjacency[np.ix_(free, free)], directed=False)
    sites = [x for x, c in zip(free, component) if c == component[free.index(10)]]
    links = [(sites.index(x), sites.index(y), z[k]) for k, (x, y) in enumerate(ends)
             if x in sites and y in sites]
    if (len(sites), len(links), len(vac.w)) != (76, 93, 26):
        raise ValueError("The enrolled bench has changed.")
    script = Path(__file__).with_name("columns.mjs")
    columns = subprocess.run(
        ["node", str(script), str(collider)], check=True, stdout=subprocess.PIPE,
        input=json.dumps(dict(edges=ends, active=sites)), text=True,
    )
    sharp = json.loads(columns.stdout)
    expected = [[t.left, t.right, int(2*t.amplitude), *t.collar, t.flux]
                for t in measure.repair_terms(6, 0)]
    if sorted(sharp["repair"]) != sorted(expected) or sharp["tested"] != 4*len(links):
        raise ValueError("Collider and OPH do not agree on the source or exchanges.")
    event["sharp_replica"] = sharp
    return Bench(event, sites, links, angles/H, vac.omega, d, inv)
