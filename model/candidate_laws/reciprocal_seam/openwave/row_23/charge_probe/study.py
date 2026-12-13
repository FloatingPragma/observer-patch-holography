"""Read a passive one-quantum rotation and stationary gap from the local strict echo."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from fractions import Fraction
import json
from math import lcm
from pathlib import Path
from types import SimpleNamespace

from mpmath import mp
import numpy as np
import sympy as sp

from ....electric import repair_terms
from ...row_04.equal_visit import acquire
from ...row_04.quantum_flight.launch import Field
from ..free_response.study import basis

HERE = Path(__file__).parent
FILE = HERE / "result.json"
UNIT = 10**14
EYE = np.eye(26, dtype=complex)


def pp(x):
    return round(float(x) * UNIT)


def signs(z):
    return [pp((1 + z.real) / 2), pp((1 + z.imag) / 2)]


def read(pair):
    x, y = pair
    return (2 * x / UNIT - 1) + 1j * (2 * y / UNIT - 1)


def deficit(v, m):
    z = read(v)
    r = read(m) / z
    c = -2 * np.log(abs(z))
    return float(26 * (1 - r.real) - c)


def signal(a, left, right, gap, n):
    # Lower at first holder stays in place on left. In the moved history
    # light traverses right, with the link impulse reversed at the detector.
    u = np.linalg.matrix_power(left, n)
    w = np.linalg.matrix_power(right, n)
    b = w @ a
    d = b - a
    vacuum = np.exp(-1j * n * gap + 1j * np.vdot(a, b).imag - np.vdot(d, d).real / 2)
    return vacuum, vacuum * u.conj().T @ (EYE - np.outer(d, d.conj())) @ w


def record(a, left, right, gap, n):
    z, M = signal(a, left, right, gap, n)
    return [signs(z), signs(np.trace(M) / 26)]


def calibration(lines, vacuum, phase):
    ref = read(vacuum)
    Z = 1 - np.array([read(row) / ref for row in lines])
    assert np.max(abs(Z.imag)) < 2e-13
    x = Z.real
    gaps = 2 * (1 - phase.real)
    assert min(x) > 0
    mass = x / gaps
    stationary = -np.angle(ref) + phase.imag @ mass
    return mass, stationary


def predict(p, base, w, phases, phase, n):
    r = phase**n
    z = np.exp(-1j * n * w + p @ (r - 1))
    weights = np.sqrt(p * base) * (1 - r.conj()) / sum(base) ** 0.5
    return np.array(
        [
            z,
            z * (1 - abs(sum(weights)) ** 2),
            z * (1 - abs(weights @ np.exp(-1j * phases)) ** 2),
            z * (1 - sum(p * abs(1 - r) ** 2) / 26),
        ]
    )


def survey(G, key):
    i, j = key
    row = G[i, :] - G[j, :]
    den = lcm(*(int(x.q) for x in row))
    x = [int(q * den) for q in row]
    fixed = 3 * (x[i] + x[j])
    lines = [
        (2 * (x[u] + x[v] + x[w]) - fixed, (u, v, w))
        for u, v, w in combinations(sorted(set(range(80)) - {i, j}), 3)
    ]
    gap, guards = min((abs(z), q) for z, q in lines)
    assert gap > 0
    return dict(
        placements=len(lines),
        positive=sum(z > 0 for z, _ in lines),
        closest=list(guards),
        min_abs=str(Fraction(gap, 36 * den)),
        max_abs=str(Fraction(max(abs(z) for z, _ in lines), 36 * den)),
    )


def contact(f, D, pinv, key):
    i, j = key

    def gap(guard):
        q = np.zeros(80)
        q[[12, 19, guard]] = 1
        q[i] = -3
        diff = 3 * D[:, f.edges.index(key)]
        assert diff[i] == 3 and diff[j] == -3
        return diff @ pinv @ (2 * q + diff) / 108

    a = f.write[:, f.edges.index(key)] * 3
    _, theta, bright, dark = basis(a)
    S = np.diag(f.phase)
    # Reflection reverses the impulse while leaving perpendicular vectors
    # fixed. Conjugation changes no eigenvalue or vacuum return.
    H = EYE - 2 * np.outer(bright, bright.conj())
    V = H @ S @ H
    alias = S.copy()
    alias[-1, -1] *= np.exp(-2j * np.pi / 13)
    g = gap(45)
    moved = gap(0)
    assert g * moved < 0
    plus = np.sqrt(1 + f.k / (9 + f.k))
    data = []
    for idx, x in enumerate([a, a * plus]):
        vac, M = signal(x, S, S, g, 1)
        lines = list(map(signs, M.diagonal()))
        p, w = calibration(lines, signs(vac), f.phase)
        gain = p / abs(a) ** 2
        assert abs(w - g) < 1e-11
        assert np.max(abs(gain - (plus if idx else 1) ** 2)) < 2e-6
        v, Y = signal(x, S, S, g, 13)
        check = list(
            map(
                signs,
                [
                    v,
                    np.vdot(bright, Y @ bright),
                    np.vdot(dark, Y @ dark),
                    np.trace(Y) / 26,
                ],
            )
        )
        if idx == 0:
            base = p.copy()
        forecast = predict(p, base, w, theta, f.phase, 13)
        error = np.max(abs(np.array(list(map(read, check))) - forecast))
        assert error < 1e-11
        data.append(
            dict(
                vacuum=signs(vac),
                mixed=signs(np.trace(M) / 26),
                lines=lines,
                inferred=pp(w),
                gain_pp8=[round(v * 1e8) for v in (gain.min(), gain.max())],
                held=check,
                prediction=list(map(signs, forecast)),
            )
        )
    moved_records = [record(a, S, S, moved, n) for n in (1, 13)]
    p, w = calibration(data[0]["lines"], data[0]["vacuum"], f.phase)
    shifted = -np.angle(read(moved_records[0][0])) + p @ f.phase.imag
    assert abs(shifted - moved) < 1e-11
    controls = {}
    for label, T in [("ordinary", S), ("rotation", V), ("wrapped", alias)]:
        controls[label] = []
        for n in [1, 13]:
            pair = record(a, S, T, g, n)
            val = deficit(*pair)
            X = np.linalg.matrix_power(T, n)
            Y = np.linalg.matrix_power(S, n)
            diff = np.linalg.norm(X - Y) ** 2
            assert abs(val) <= diff / 2 + 1e-12
            lower = (1 - abs((X - EYE) @ a) @ abs((X - EYE) @ a)) * diff / 2
            assert val >= lower - 1e-12
            if label == "rotation":
                assert abs(read(pair[0]) - read(record(a, S, S, g, n)[0])) < 1e-12
            # A supplied terminal operation can exactly imitate this target.
            assert np.linalg.norm(X @ Y.conj().T @ Y - X) < 1e-12
            controls[label].append(dict(raw=pair, deficit_pp12=round(val * 1e12)))
    # This fixed conditional analyser imitates the changed rotation after
    # one record. Zero-delay calibration distinguishes the two.
    fixed = V @ S.conj().T
    calibration_control = {}
    for label, U in [("ordinary", EYE), ("fixed", fixed)]:
        pair = record(a, EYE, U, 0.0, 1)
        calibration_control[label] = dict(
            raw=pair, deficit_pp12=round(1e12 * deficit(*pair))
        )
    return dict(
        immediate=calibration_control,
        owners=list(key),
        stationary=pp(g),
        relocated=pp(moved),
        relocated_records=moved_records,
        ordinary=data[0],
        inserted=data[1],
        checks=controls,
    )


def resolved_modes(f, keys):
    """Resolve the 10^-14 detector grid before rounding individual lines."""
    with mp.workdps(40):
        b = mp.matrix(f.c.tolist())
        for j, area in enumerate(f.area):
            b[:, j] /= mp.sqrt(float(area))
        values, vectors = mp.eigsy(b.T * b)
        assert abs(values[0]) < mp.mpf("1e-35")
        k = list(values)[1:]
        nu = [mp.sqrt(x * (1 - x / 36)) for x in k]
        phase = np.array([complex(1 - x / 18, -y / 3) for x, y in zip(k, nu)])
        write = np.zeros_like(f.write)
        for key in keys:
            i = f.edges.index(key)
            u = b[i, :] * vectors[:, 1:]
            write[:, i] = [
                complex(a * (y - mp.j * x / 6) / (x * mp.sqrt(36 * y)))
                for a, x, y in zip(u, k, nu)
            ]
            # A change in eigenvector sign rotates both write and analyser.
            np.testing.assert_allclose(
                abs(write[:, i]), abs(f.write[:, i]), atol=1e-12, rtol=0
            )
        np.testing.assert_allclose(phase, f.phase, atol=1e-13, rtol=0)
        return SimpleNamespace(
            edges=f.edges, k=np.array(k, float), phase=phase, write=write
        )


def run(mounted=False):
    t, c, area, D, strict, digest = acquire.chart(1, mounted)
    assert strict == {(1, 3): 1, (10, 11): 1, (25, 66): 1}
    arms = repair_terms(6, 0)
    for coin in (0, 1):
        pair = [x for x in arms if x.collar[0] == coin]
        assert sorted((x.flux, x.amplitude * 2) for x in pair) == [(0, -1), (3, 1)]
        for x in pair:
            assert len(repair_terms(x.left, x.right)) == 1
    f = Field(c.toarray(), area, t.seams, 1)
    source = (HERE.parent / "free_response/result.json").read_bytes()
    prior = json.loads(source)
    assert prior["archive_sha256"] == digest
    assert (
        max(abs(-np.angle(f.phase) - np.array(prior["frequencies"]) / prior["unit"]))
        < 1e-12
    )
    D = D.toarray()
    f = resolved_modes(f, strict)
    exact = sp.zeros(80)
    exact[1:, 1:] = sp.Matrix((D @ D.T)[1:, 1:].astype(int)).inv()
    G = np.array(exact, float)
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        source_sha256=sha256(source).hexdigest(),
        seed=2026120113,
        unit=UNIT,
        guards=[12, 19, 45],
        alternative=[12, 19, 0],
        waits=[1, 13],
        survey=[survey(exact, key) for key in strict],
        contacts=[contact(f, D, G, key) for key in strict],
    )


if __name__ == "__main__":
    opts = ArgumentParser()
    opts.add_argument("--mounted", action="store_true")
    opts.add_argument("--write", action="store_true")
    args = opts.parse_args()
    reports = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(reports, indent=2) + "\n")
    assert json.loads(FILE.read_text()) == reports
    for row in reports["contacts"]:
        print(row["owners"], row["stationary"] / UNIT, row["relocated"] / UNIT)
        for name in ("ordinary", "inserted"):
            obj = row[name]
            vals = [read(t) for t in obj["held"]]
            print(
                name, obj["gain_pp8"], [(q / vals[0]).real for q in vals], abs(vals[0])
            )
        print(
            {k: [z["deficit_pp12"] / 1e12 for z in b] for k, b in row["checks"].items()}
        )
