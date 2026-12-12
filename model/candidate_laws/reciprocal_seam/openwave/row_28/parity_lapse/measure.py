"""Passive-clock comparison and a parity source on the fully enrolled chart."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ....electric import CHARGE_THIRDS as Q, swap_term

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
CLOCK = HERE.parents[1] / "row_27/pentagon_light/proper_frequency/readings.json"
POLE = [0, 1024, 768, 512, 256]
GRID = 10**14
PPM = 50


def invert(r, ratios):
    """Exact positive squared ratios at x = 0,1,2. Return lambda and x=3."""
    r = list(map(F, r))
    if len(r) != 3 or not 0 < r[0] < r[1] < r[2] or len(ratios) != 2:
        raise ValueError("three ordered stations required")
    rows = [list(map(F, row)) for row in ratios]
    if any(len(row) != 3 or min(row) <= 0 for row in rows):
        raise ValueError("three positive comparisons per pair required")
    t0 = None
    for a, b, d in rows:
        if a == b == d:
            continue
        if d - 2 * b + a == 0:
            raise ValueError("linear change")
        t = 2 * (d - b) / (d - 2 * b + a)
        if t0 is not None and t0 != t:
            raise ValueError("inconsistent reference")
        t0 = t
    if t0 is None:
        raise ValueError("flat on both pairs")
    if 0 <= t0 <= 2:
        raise ValueError("reference lapse crosses zero")
    t = [t0]
    gains = []
    for a, b, d in rows:
        c = t0 * a - (t0 - 1) * b
        if c <= 0:
            raise ValueError("invalid gain")
        t.append(t0 * a / c)
        gains.append(c)
    u, v = [(t[i + 1] - t[i]) / (r[i + 1] - r[i]) for i in range(2)]
    a, b = [r[i] ** 2 + r[i] * r[i + 1] + r[i + 1] ** 2 for i in range(2)]
    if b * u == a * v:
        raise ValueError("singular area differences")
    k = (b - a) / (b * u - a * v)
    lam = (u - v) / (b * u - a * v)
    if min(k * (ti - x) for ti in t for x in range(3)) <= 0:
        raise ValueError("nonstatic solution")
    held = None
    if all(k * (ti - 3) > 0 for ti in t):
        held = [c * (ti - 3) / (t0 - 3) for c, ti in zip(gains, t[1:])]
    return lam, held


def source():
    """Twice H in the two orientation bases. Check sharp parity and reversibility."""
    eye = np.eye(2, dtype=int)
    basis = [(4, 0), (0, 4)]
    S = np.zeros_like(eye)
    for j, word in enumerate(basis):
        out = swap_term(*word)
        assert Q[word[0]] == Q[word[1]] == out.flux == 0 and out.amplitude == 1
        S[basis.index((out.left, out.right)), j] = 1
    H = 16 * eye + eye - S
    joint = np.kron(H, eye) + np.kron(eye, H)
    Z = np.diag([1, -1])
    modes = {s: np.array([1, s]) for s in (1, -1)}
    rows = []
    for s, t in product(modes, repeat=2):
        v, w = modes[s], modes[t]
        assert np.array_equal(Z @ v, modes[-s])
        assert np.array_equal(S @ v, s * v)
        assert np.array_equal((eye - S) @ v, (1 - s) * v)
        # Apply the supplied -i phase, then a registered quarter exchange.
        # Both factors of sqrt(2) are retained until after multiplication.
        read = (eye + 1j * S) @ (np.diag([1, -1j]) @ v) / 2
        assert np.array_equal(read, [1, 0] if s == 1 else [0, 1j])
        y = np.kron(v, w)
        assert np.all(y**2 == 1)
        energy = 16 + (1 - s) // 2 + (1 - t) // 2
        assert np.array_equal(joint @ y, 2 * energy * y)
        rows.append(dict(parity=[s, t], work=energy, charge_write=0))
    return rows


def field(neighbors):
    """Return integer potentials and a certified bound on each edge error."""
    n = len(neighbors)
    assert neighbors.shape == (5120, 3)
    a = sp.csc_matrix(
        (np.ones(3 * n), (np.repeat(np.arange(n), 3), neighbors.ravel())), shape=(n, n)
    )
    assert (a != a.T).nnz == 0 and a.nnz == 3 * n
    M = splu((3 * sp.eye(n) - a).tocsc()[1:, 1:])

    def solve(sites, word):
        q = np.zeros(n, dtype=np.int64)
        q[sites] = [Q[c] for c in word]
        assert q.sum() == 0
        v = np.r_[0.0, M.solve(q[1:].astype(float))]
        assert np.max(abs(v)) < 100
        z = np.rint(GRID * v).astype(np.int64)
        residual = 3 * z - z[neighbors].sum(axis=1) - GRID * q
        err = int(abs(residual).sum()) // 2
        assert residual.sum() == 0 and err < 10_000
        return z, err

    return solve


def endpoint(counts, data, prediction):
    n = data["N"]
    disk = 2 * np.sqrt(np.log(2 * data["budget"] / 0.01) / n) + 2e-10
    xy = 2 * np.array(counts) / n - 1
    z = xy[..., 0] + 1j * xy[..., 1]
    assert z.shape == (2, 4) and np.min(abs(z)) > disk
    angle = np.angle(z[:, 0] * z[:, 1] * np.conj(z[:, 2] * z[:, 3])) / 4
    raw = angle[0] - angle[1]
    err = np.arcsin(disk / abs(z)).mean(axis=1).sum()
    phase = raw + round((prediction - raw) / (pi / 2)) * (pi / 2)
    assert abs(phase - prediction) <= err + 685 * 3 / 108e9 and err < 3e-6
    return phase, err


def run():
    manifest = sha256((RUNS / "manifest.json").read_bytes()).hexdigest()
    path = RUNS / "level4-seed2026120113.npz"
    archive = sha256(path.read_bytes()).hexdigest()
    receipt = sha256(CLOCK.read_bytes()).hexdigest()
    assert receipt == "3d52fa2d16137d171f989c1c44483ecd516f1fac821e5fef5246924be482836d"
    data = json.loads(CLOCK.read_bytes())
    metadata = data["source"]
    assert (manifest, archive) == (
        metadata["manifest_sha256"],
        metadata["archive_sha256"],
    )
    neighbors = np.load(path, allow_pickle=False)["neighbors"]
    solve = field(neighbors)
    for cycle in [
        POLE,
        data["emitter"]["owners"],
        *[row["owners"] for row in data["rows"]],
    ]:
        assert len(set(cycle)) == len(cycle)
        if cycle is not POLE:
            assert not set(POLE).intersection(cycle)
        assert all(v in neighbors[u] for u, v in zip(cycle, cycle[1:] + cycle[:1]))
    test_word = [5, 1, 2, 3, 4]
    v, e = solve(POLE, test_word)
    s = swap_term(5, 4).flux
    assert s == 3 and data["emitter"]["crossings"] == 685
    rows = []
    for row in data["rows"]:
        face = row["face"]
        first, last = [a["mark"] for a in data["records"][str(face)]]
        dt = last - first
        assert dt == 685
        owners = row["owners"]
        word = data["words"][row["word"]]
        assert word[:2] == [5, 4] and len(owners) == 6
        reads = []
        shifts = []
        differences = []
        errors = []
        for i in range(6):
            ports = owners[i:] + owners[:i]
            a, b = ports[:2]
            rates = []
            for label, recorded in zip([word, [4, 5, *word[2:]]], row["seam"][i]):
                z, err = solve(ports, label)
                d = int(z[a] - z[b])
                assert abs(d - recorded * (GRID // 10**9)) <= GRID // (2 * 10**9) + err
                rates.append(d)
            gap = -s * sum(rates) / (108 * GRID)
            assert abs(gap - row["rad_per_record"][i]) < 1.1e-11
            pred = -dt * s * sum(row["seam"][i]) / 108e9
            phase, error = endpoint(row["endpoint_counts"][i], data, pred)
            assert abs(phase - row["received_phase"][i]) < 6e-12
            reads.append(phase)
            errors.append(error)
            dif = int(v[a] - v[b])
            differences.append(dif)
            der = -s * dt * dif / (54 * GRID)
            tol = s * dt * e / (54 * GRID)
            assert abs(4 * (gap + der / dt)) < pi
            assert abs(der - round(der, 6)) + tol < 5e-7
            # One can see the electric change even without the extra windings.
            assert abs(der - round(der / (pi / 2)) * (pi / 2)) - tol > 4 * error
            shifts.append(round(der, 6))
        assert sum(differences) == 0
        mean = float(np.mean(reads))
        assert abs(mean - row["mean"]) < 6e-12
        assert PPM * 1e-6 * mean > 4 * max(errors)
        rows.append(
            dict(
                face=face,
                word=row["word"],
                arrival=[first, last],
                signed_mean_rad=round(mean, 9),
                electric_shifts_rad=shifts,
                mean_electric_shift_exact=0,
                parity_shift_exact=0,
                common_control_rad=round(mean * PPM * 1e-6, 9),
            )
        )
    return dict(
        release=metadata["release"],
        manifest_sha256=manifest,
        archive_sha256=archive,
        clock_sha256=receipt,
        contacts=[POLE[:2], POLE[2:4]],
        stationary_source=source(),
        electric_control=dict(rim=POLE, word=test_word),
        control_ppm=PPM,
        baseline_phase_error_bound_rad=3e-6,
        receivers=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    output = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print("Verified the source and all 36 clock comparisons.")
    else:
        print(output, end="")
