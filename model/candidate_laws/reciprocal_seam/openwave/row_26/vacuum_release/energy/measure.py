"""Optical energy of a conical defect, independent of the material release."""

import argparse
from hashlib import sha256
import json
from math import exp, log, sqrt, floor, ceil
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

from ....receipts import matches
from ..cone.lattice import read, sector_matrix
from ..cone.measure import factor
from ..measure import clean
from ..sphere import SEED, Survey

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[3] / "runs"
ARCHIVE_MANIFESTS = {
    3: "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    4: "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
}
TRIALS = 2**48
BANKS = 8192
KEY = 2026121210
T = log(2 * BANKS / 0.01)
EPS = 2 * sqrt(T / TRIALS) + 2 * T / TRIALS


def flat(n, m):
    """Periodic triangular reference and bound for a square torus."""
    x = (2 * np.pi / n) * np.arange(n)
    y = (2 * np.pi / m) * np.arange(m)
    cutoff = n * n // 256
    value = tail = 0.0
    for row in x:
        lam = 6 - 2 * (np.cos(row) + np.cos(y) + np.cos(y - row))
        w2 = lam * (1 - lam / 36)
        value += np.sqrt(w2).sum() / 2
        if n == m:
            tail += np.sum(abs(1 - w2 / 5) ** cutoff)
    value /= n * m
    if n != m:
        return value
    # The infinite-lattice energy is at least this torus value. The
    # remainder bounds winding walks via the short and long parts.
    assert cutoff > 0
    error = (
        sqrt(5) / 2 * (4 * exp(-n * n / (8 * cutoff)) + tail / (n * m * sqrt(cutoff)))
    )
    return value, error


def wall_energy(fan, wall):
    total = 0.0
    for j in range(fan // 2 + 1):
        matrix, _ = sector_matrix(fan, wall, j)
        lam = np.linalg.eigvalsh(matrix)
        assert lam.min() > 0 and lam.max() < 9 + 1e-9
        total += (
            (1 if j == 0 or 2 * j == fan else 2)
            * np.sqrt(lam * (1 - lam / 36)).sum()
            / 2
        )
    return total


def wall_panel(wall):
    # The field energy reads the blank chart with no tag or launch.
    e4, e5, e6 = (wall_energy(p, wall) for p in (4, 5, 6))
    m4 = e4 - 4 * e6 / 6
    m5 = e5 - 5 * e6 / 6
    assert 0 < m5 < m4 < 2 * m5
    row = dict(wall=wall, energies=[e4, e5, e6], excesses=[m4, m5], ratio=m4 / m5)
    if wall == 20:
        # Same carrier, depth and wall. Remove the six-sector response.
        shots = [read(p, wall) for p in (4, 5, 6)]
        selected = {}
        for q in ("1", "-3"):
            a, b, c = (
                next(t["tags"][q]["scaled_inward"] for t in batch if t["depth"] == 6)
                for batch in shots
            )
            selected[q] = dict(radial_coefficients=[a, b, c], ratio=(a - c) / (b - c))
            assert b > c and (a - c) / (b - c) > 2
        row.update(depth=6, material=selected)
    return row


def moments(chart):
    """Two receiver variances in units of κ A_f and the direct c5 energy."""
    area = np.array(chart.areas, float)
    ii, jj, vv = zip(
        *[(i, j, v) for j, face in enumerate(chart.curl) for i, v in face.items()]
    )
    c = coo_matrix((vv, (ii, jj)), shape=(len(chart.seams), chart.faces)).tocsr()
    d = np.sqrt(area)
    lam, u = eigh((c.T @ c).toarray() / d[:, None] / d[None, :])
    assert abs(lam[0]) < 1e-9 < lam[1] and lam[-1] < 9 + 1e-9
    lam = lam[1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    J = lam**2 / (2 * omega)
    P = omega / 2 + J / 36
    sites = (u[:, 1:] ** 2) @ np.column_stack([P, J])
    direct = omega.sum() / 2
    assert abs(direct - np.sum(sites[:, 0] - sites[:, 1] / 36)) < 1e-9
    return area, sites, direct


def sphere(level, ref, err, rng):
    s = Survey(level)
    area, means, total = moments(s.full)
    assert s.poles[0] == 0 and np.sum(area < 1) == 12
    assert np.isclose(area.sum(), len(s.g) / 2)
    samples = means * rng.chisquare(TRIALS, size=means.shape) / TRIALS
    assert np.all(abs(samples - means) < EPS * means)

    def measure(ids, divisor):
        p, j = samples[ids].sum(axis=0)
        a = area[ids].sum()
        surplus = (p - j / 36 - a * ref) / divisor
        radius = EPS / (1 - EPS) * (p + j / 36) / divisor
        low = surplus - radius - a * err / divisor
        high = surplus + radius
        exact = ((means[ids, 0] - means[ids, 1] / 36).sum() - a * ref) / divisor
        assert 0 < low < exact < high
        return dict(
            area=a,
            flux_second=p,
            curl_second=j,
            excess=exact,
            local_interval=[floor(low * 1e7) / 1e7, ceil(high * 1e7) / 1e7],
        )

    k = 2**level
    rings = [
        measure([f for f, r in s.dp.items() if r <= n], 1) for n in range(k // 2 + 1)
    ]
    global_row = measure(np.arange(len(area)), 12)
    finite = (total - flat(2 * k, 5 * k) * area.sum()) / 12
    raw = (RUNS / f"level{level}-seed{SEED}.npz").read_bytes()
    return dict(
        level=level,
        archive_sha256=sha256(raw).hexdigest(),
        poles=s.poles,
        core_owners=sorted(int(i) for i, f in s.faces.items() if 0 in f),
        faces=len(area),
        total_energy=total,
        per_tip=global_row,
        finite_torus_per_tip=finite,
        through_shell=rings,
    )


def run(archive=None):
    raw = (RUNS / "manifest.json").read_bytes()
    release = json.loads(raw)["release"]
    assert release == "20261203-electric-seams-v1"
    assert (
        sha256(raw).hexdigest()
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    if archive is not None:
        for level, digest in ARCHIVE_MANIFESTS.items():
            data = (archive / f"level{level}/manifest.json").read_bytes()
            assert sha256(data).hexdigest() == digest
            assert json.loads(data)["release"] == release
    ref, err = flat(2048, 2048)
    rng = np.random.default_rng(KEY)
    spheres = [sphere(level, ref, err, rng) for level in (3, 4)]
    assert sum(2 * r["faces"] for r in spheres) <= BANKS
    result = clean(
        dict(
            release=release,
            manifest_sha256=sha256(raw).hexdigest(),
            run_manifests=ARCHIVE_MANIFESTS,
            seed=SEED,
            trials=TRIALS,
            key=KEY,
            relative_error=EPS,
            spheres=spheres,
            cones=[wall_panel(n) for n in (20, 32, 48)],
            ideal_angular_ratio=factor(6 / 4) / factor(6 / 5),
        )
    )
    result["reference"] = round(ref, 13)
    result["reference_upper_error"] = ceil(err * 1e12) / 1e12
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are part of the energy audit")
    result = run(args.archive)
    if args.verify:
        assert matches(HERE / "energy.json", result)
        print(
            "Verified the two complete spheres, three cone walls and exterior quadrature counts."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
