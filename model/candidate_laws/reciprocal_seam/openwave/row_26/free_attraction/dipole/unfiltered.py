"""Look for an unconditioned even response of a neutral body at finite dwell.

The second-order position prediction uses derivatives of the full propagator.
Direct pulse exposures on the two electrode polarities check it separately.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, diags
from scipy.sparse.linalg import expm_multiply

from ....experiments.star_source import chart
from ....receipts import matches
from .independent import build, CHARGE_THIRDS
from .measure import analyze, settings

HERE = Path(__file__).resolve().parent


class Meter:
    def __init__(self, row, mode, medium=4, rate=1 / 18):
        sys, M, g, choices = settings(row, medium, rate)
        line, density = choices[mode]
        assert np.allclose(density, np.eye(len(density)) / len(density))
        self.rate = rate
        self.psi = line.mode / np.sqrt(len(density))
        self.h = sys["H"] - diags(np.full(len(self.psi), line.energy))
        self.g = sys["coordinates"] @ g
        self.q = sys["charge"]
        self.xy = M[:10, :2]
        x = sys["coordinates"] @ M
        self.chi = np.array(analyze(M, g, line, density)["polarimeter"])
        self.z = x[:, :2] - x[:, 2:] @ self.chi.T
        # At zero source the mixed launch is stationary with zero vector mean.
        assert np.linalg.norm(self.h @ self.psi) < 1e-11
        assert np.linalg.norm((self.psi**2).sum(axis=1) @ self.z) < 1e-10
        assert abs(self.chi[0, 0] - self.chi[1, 1]) < 1e-10

    def pulse(self, t, work):
        def position(sign):
            h = self.h + diags(sign * work)
            final = expm_multiply(-1j * t * h, self.psi)
            assert abs(np.linalg.norm(final) - 1) < 1e-11
            delta = (abs(final) ** 2 - self.psi**2).sum(axis=1)
            return delta @ self.z * (2 / t**2)

        a, b = position(1), position(-1)
        return (a + b) / 2, (a - b) / 2

    def multipoles(self, axis):
        x, y = axis
        p = self.xy @ np.array([[x, -y], [y, x]])
        coeff = -3 * np.sqrt(3) / (2 * np.pi) * self.rate
        return 2 * coeff * (self.q @ p[:, 0]), coeff * (
            self.q @ (p[:, 0] ** 2 - p[:, 1] ** 2)
        )

    def quadratic(self, t, work):
        """Coefficient of s² in the normalized displacement under H+sW."""
        h, w = self.h, diags(work)
        block = bmat([[h, None, None], [w, h, None], [None, w, h]], format="csr")
        v = np.vstack([self.psi, np.zeros_like(self.psi), np.zeros_like(self.psi)])
        z = expm_multiply(-1j * t * block, v)
        v0, v1, v2 = np.split(z, 3)
        assert np.max(abs(v0 - self.psi)) < 1e-11
        d = (abs(v1) ** 2 + 2 * (v0.conj() * v2).real).sum(axis=1)
        assert abs(d.sum()) < 1e-11
        return d @ self.z * (2 / t**2)

    def predict(self, t, axis):
        dipole, quadrupole = self.multipoles(axis)
        second = self.quadratic(t, dipole)
        third = (
            self.quadratic(t, dipole + quadrupole)
            - self.quadratic(t, dipole - quadrupole)
        ) / 2
        return second, third


def rounded(v):
    return np.asarray(v).round(11).tolist()


def check(rows, mode, medium, t):
    meter = Meter(rows[0], mode, medium)
    second, third = meter.predict(t, [1, 0])
    # Reflection through the y axis takes the x-directed challenge to
    # its negative. Only the transverse coefficient of order two survives.
    assert abs(second[0]) + abs(third[1]) < 1e-10
    rotated = []
    for sign in [1, -1]:
        a = np.array([0, sign])
        q, c = meter.predict(t, a)
        assert abs(q[1] + second[1]) + abs(c[1] - sign * third[0]) < 1e-10
        v, odd = meter.pulse(t, meter.multipoles(a)[0] / 64)
        assert np.linalg.norm(v * 64**2 - q) < 1e-6
        rotated.append([float(a @ q), float(a @ c), float(a @ v * 64**2)])
    direct = []
    for row in rows:
        r = row["radius"]
        probe = Meter(row, mode, medium)
        even, odd = probe.pulse(t, probe.g)
        uniform, _ = probe.pulse(t, probe.multipoles([1, 0])[0] / r)
        assert abs(uniform[0]) < 1e-11
        direct.append(
            [r, even[0] * r**3, even[1] * r**2, uniform[1] * r**2, odd[0] * r]
        )
    assert (
        np.max(abs(np.array(direct[-1][1:4]) - [third[0], second[1], second[1]])) < 2e-6
    )
    return dict(
        medium=medium,
        mode=mode,
        dwell=t,
        second=rounded(second),
        third=rounded(third),
        opposite_bearings=rounded(rotated),
        direct=rounded(direct),
    )


def actual(data, mode, t):
    values = []
    for row in data["probes"]:
        m = Meter(row, mode)
        even, odd = m.pulse(t, m.g)
        values.append([row["center"], *even, *odd])
    y = np.array(values)
    a, b = y[:, 1] + y[:, 3], y[:, 1] - y[:, 3]
    return dict(
        mode=mode,
        dwell=t,
        trees=len(y),
        first=rounded(values[0]),
        even_inward=int(sum(y[:, 1] > 1e-10)),
        inward_on_both=int(sum(np.minimum(a, b) > 1e-10)),
        inward_sites=[
            int(v)
            for v, keep in zip(y[:, 0], np.minimum(a, b) > 1e-10, strict=True)
            if keep
        ],
        even_range=rounded([min(y[:, 1]), max(y[:, 1])]),
    )


def labeled_counts(data):
    # First passing site found in the survey, examined retrospectively.
    # The two polarities share one launch and one fixed calibration.
    row = next(r for r in data["probes"] if r["center"] == 52)
    m = Meter(row, "unread")
    z, zz = m.pulse(1, m.g)
    transfer = 0.0139480649
    assert np.max(abs(m.chi - transfer * np.eye(2))) < 1e-10
    words, flux, h, _, index, signs = build()
    psi = m.psi[index] * signs[:, None]
    x = np.array(row["inward"])
    raw = (words != 4) @ x / 4
    calibrated = raw - transfer * (np.array(CHARGE_THIRDS)[words] @ x)
    seed = 2026121205
    rng = np.random.default_rng(seed)
    shots = 2**45
    # A fixed reading maps the observed word to an independent binary
    # acceptance probability. Both coordinates lie between -1 and 1.
    assert max(np.max(abs(y)) for y in (raw, calibrated)) <= 1
    eps = 2 * np.sqrt(np.log(2 * 6 / 0.01) / (2 * shots))
    seen = []
    for sign in (0, 1, -1):
        incident = sign * np.array(row["flux"])
        Hamiltonian = h + diags(((flux + incident) ** 2).sum(axis=1) / 18)
        final = expm_multiply(-1j * Hamiltonian, psi)
        p = (abs(final) ** 2).sum(axis=1)
        assert abs(p.sum() - 1) < 1e-10
        y = np.array([p @ raw, p @ calibrated])
        assert abs(y[1] - (abs(sign) * z[0] + sign * zz[0]) / 2) < 1e-10
        estimate = 2 * rng.binomial(shots, (1 + y) / 2) / shots - 1
        assert np.max(abs(y - estimate)) < eps
        seen.append(estimate)
    delta = np.array(seen[1:]) - seen[0]
    lo = np.floor(1e9 * (delta - 2 * eps)) / 1e9
    hi = np.ceil(1e9 * (delta + 2 * eps)) / 1e9
    assert min(lo[:, 1]) > 0 and lo[0, 0] > 0 and hi[1, 0] < 0
    return dict(
        seed=seed,
        shots=shots,
        addresses=row["addresses"],
        calibration=transfer,
        raw=rounded(np.column_stack([lo[:, 0], hi[:, 0]])),
        calibrated=rounded(np.column_stack([lo[:, 1], hi[:, 1]])),
    )


def run():
    meta = chart.manifest()
    data = chart.all_probes()
    rows = [r for r in data["regular"] if r["radius"] in (4, 8, 32, 64)]
    return dict(
        meta=meta,
        labeled=labeled_counts(data["registered"]),
        registered=[
            actual(data["registered"], mode, 1) for mode in ("ground", "unread")
        ],
        regular=[
            check(rows, mode, medium, t)
            for mode in ("ground", "unread")
            for medium, t in ((4, 1), (4, 4), (0, 1))
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = run()
    if args.verify:
        assert matches(HERE / "unfiltered.json", record)
        print("Verified the direct unfiltered pulses and second-order response.")
    else:
        print(json.dumps(record, indent=2))
