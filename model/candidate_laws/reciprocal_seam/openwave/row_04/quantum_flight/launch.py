"""The earlier two paths, and every simple six-seam rim in the Level 1 chart."""

from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ....observer_tests.photon.charge_loop_quantum import measure as old
from ...row_29.forced_step.forced_step import archive, sphere_chart
from ..released_phase import require

RUNS = Path(__file__).resolve().parents[3] / "runs"
PIN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
SLICE = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
H, K = old.H, old.KAPPA


class Field:
    def __init__(self, c, area, edges, nullity):
        self.edges = edges
        self.c = c
        self.area = np.asarray(area, float)
        b = c / np.sqrt(self.area)
        k, v = np.linalg.eigh(b.T @ b)
        require(np.count_nonzero(abs(k) < 1e-10) == nullity, "total flux")
        self.k = k = k[nullity:]
        require(k[0] > 1e-6 and k[-1] <= 9 + 1e-10, "unstable step")
        self.v = v[:, nullity:]
        self.u = u = b @ v[:, nullity:]
        self.nu = nu = np.sqrt(k * (1 - H**2 * k / 4))
        self.phase = np.exp(-2j * np.arcsin(H * np.sqrt(k) / 2))
        self.write = ((nu - 0.5j * H * k) / (k * np.sqrt(2 * K * nu)))[:, None] * u.T
        self.field = u * np.sqrt(K / (2 * nu))
        np.testing.assert_allclose(
            c.T @ self.field @ self.write.real * 2, c.T, atol=1e-12
        )

    def propagate(self, pulses):
        """Check all 70 signed updates both in the seam chart and in oscillators."""
        e, flux = np.zeros(len(self.edges)), np.zeros(len(self.area))
        d = np.zeros_like(self.phase)
        for j in old.spaced(pulses, 7):
            e += j
            flux -= H * (self.c.T @ e)
            e += H * self.c @ (flux / self.area)
            d = self.phase * (d + self.write @ j)
            x = self.u.T @ e / self.k
            np.testing.assert_allclose(x, np.sqrt(2 * K / self.nu) * d.real, atol=3e-12)
        return d, e, flux

    def launch(self, arms):
        (a, e, p), (b, f, q) = [self.propagate(arm) for arm in arms]
        d = (a - b) / 2
        np.testing.assert_allclose(2 * self.field @ d.real, (e - f) / 2, atol=1e-11)
        return d, (e - f) / 2, (p - q) / 2, (a + b) / 2


def aperture():
    require(
        sha256((RUNS / "level202-r7904/manifest.json").read_bytes()).hexdigest()
        == SLICE,
        "slice",
    )
    room, w, arms, paths = old.setup()
    require(w["manifestSHA256"] == SLICE, "wiring")
    chart = old.load_chart()
    field = Field(room.C, np.ones(3), chart.edges, 0)
    d, e, p, mid = field.launch(arms[:2])
    x, y = [room.history(old.spaced(a, 7)) for a in arms[:2]]
    # Eigenvectors can have opposite signs. Compare intensities.
    np.testing.assert_allclose(abs(d), abs(x - y) / 2, atol=1e-13)
    return field, (2, old.SOURCE, paths[0][:6], d, e, p, (), mid)


def complete():
    raw = (RUNS / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PIN, "manifest")
    require(json.loads(raw)["release"] == "20261203-electric-seams-v1", "release")
    t = sphere_chart("level1", "c2", *archive(1))
    require(len(t.owners) == 80, "component")
    c = np.zeros((len(t.seams), t.faces))
    for j, col in enumerate(t.curl):
        for i, v in col.items():
            c[i, j] = v
    field = Field(c, t.areas, t.seams, 1)
    cases = []
    for j, rim in enumerate(t.curl):
        if len(t.boundary[j]) != 6 or len(rim) != 6:
            continue
        follow = {t.seams[i][::v][0]: t.seams[i][::v][1] for i, v in rim.items()}
        if len(follow) != 6 or len(set(follow) | set(follow.values())) != 6:
            continue
        path = [min(follow)]
        for _ in range(5):
            path.append(follow[path[-1]])
        require(len(set(path)) == 6 and follow[path[-1]] == path[0], "rim")
        chart = SimpleNamespace(edges=t.seams, faces=[path])
        extra = sorted(set(t.owners) - set(path))[:3]
        for starter in sorted(path):
            stocks = dict.fromkeys(t.owners, 0)
            stocks.update(zip(extra, (2, 3, 5)))
            stocks[starter] = 1
            require(
                sum(old.CHARGE_THIRDS[x] for x in stocks.values()) == 0, "net charge"
            )
            (a, route), (b, _) = [
                old.circuit(chart, stocks, 0, starter, sign) for sign in (1, -1)
            ]
            np.testing.assert_array_equal(sum(a), -c[:, j])
            np.testing.assert_array_equal(sum(b), c[:, j])
            d, e, p, mid = field.launch((a, b))
            cases.append((j, starter, route[:6], d, e, p, extra, mid))
    require(len(cases) > 0, "empty chart")
    return field, cases
