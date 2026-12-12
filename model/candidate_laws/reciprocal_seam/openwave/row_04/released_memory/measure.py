"""Compare phase records on each unbooked three-birth release. No trajectory flags."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import exp, isqrt
from pathlib import Path
import argparse
import json

import numpy as np
import sympy as sp

from ...row_23.pair_response import measure as native
from ...row_23.released_onset import compare, controls

HERE = Path(__file__).resolve().parent
PAIRS = ((1, 3), (10, 11), (25, 66))
WAITS = (0, 1, 594, 712, 1024, 1025, 1144, 2048, 4096, 8192)
TAGS = (1, -1, 1j, -1j)
SEED = 2026121304
TRIALS = 2**33
OUT = HERE / "readings.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(value, why):
    if not value:
        raise ValueError(why)


def chart_bounds(C, corners, contacts):
    """Rational checks of the entire optical interval and both moments."""
    X = sp.Matrix(C.tolist())
    a = sp.Matrix(corners.tolist()) / 6
    A = sp.diag(*a)
    H = X.T * X
    require(X * sp.ones(len(a), 1) == sp.zeros(X.rows, 1), "constant face")
    pivots = []
    for test in (H - A + 2 * a * a.T / sum(a), 9 * A - H):
        L, D = test.LDLdecomposition(hermitian=False)
        require(L * D * L.T == test and min(D.diagonal()) > 0, "optical interval")
        pivots.append(str(min(D.diagonal())))
    P = (H + sp.ones(len(a))).inv()
    bounds = []
    for s in contacts:
        row = X[s, :]
        r = Q((row * P * row.T)[0])
        m = Q((row * A.inv() * row.T)[0])
        ratio = (Q(7, 2) * r - m / 4) / (Q(7, 60) * r + m / 20)
        require(r > 0 and ratio > 0, "contact projections")
        bounds.append([str(r), str(m), str(ratio)])
    return pivots, bounds


def history(C, corners, seams):
    """Advance all three actual seam pulses. The free field never reads an input tag."""
    D = C / np.sqrt(corners / 6)
    M = D.T @ D
    # Symmetric field coordinates. The constant face has zero response.
    w, U = np.linalg.eigh(M)
    require(abs(w[0]) < 1e-11 and 1 < w[1] <= w[-1] < 9, "optical domain")
    w, U = w[1:], U[:, 1:]
    freq = np.sqrt(w * (1 - w / 36))
    duration = max(WAITS) + 1
    S = np.eye(len(C))[:, seams] * 3
    E = S.copy()
    B = np.zeros((len(corners), 3))
    phase = np.zeros((3, 3))
    phases = np.empty((duration, 3, 3))
    loss = np.empty((duration, 3))
    for n in range(duration):
        phases[n] = phase
        # At the terminal return subtract the single launch displacement.
        x = (U.T @ D.T @ (E - S)) / w[:, None]
        p = (U.T @ B) - w[:, None] * x / 6
        loss[n] = (freq @ (x * x) + (1 / freq) @ (p * p)) / (4 * native.KAPPA)
        phase += E[seams] / (2 * native.KAPPA)
        B -= (D.T @ E) / 3
        E += (D @ B) / 3
    np.testing.assert_allclose(phases, phases.transpose(0, 2, 1), atol=1e-8, rtol=0)
    angles = np.empty((3, duration, 4))
    for i in range(3):
        j, k = [a for a in range(3) if a != i]
        for b in range(4):
            angles[i, :, b] = (
                phases[:, i, i]
                + 2 * (b % 2) * phases[:, i, j]
                + 2 * (b // 2) * phases[:, i, k]
            )
    return -loss.T[:, :, None] - 1j * angles


def partitions():
    """Each partition occurs once, up to renaming its messages."""
    for v in product(range(4), repeat=3):
        p = (0,) + v
        if all(x <= 1 + max(p[:i]) for i, x in enumerate(p) if i):
            yield p


def opt(z):
    """Four equally weighted spectator charge labels. One best decoder per message."""
    table = [[] for _ in range(4)]
    for p in partitions():
        K = max(p) + 1
        table[K - 1].append(0.5 + np.abs(z @ np.eye(K)[list(p)]).sum(axis=-1) / 8)
    require([len(t) for t in table] == [1, 7, 6, 1], "partition enumeration")
    return np.array([np.max(t, axis=0) for t in table])


def sample(rng, z):
    """A new batch per label and terminal setting, with all charge classes counted."""
    table = []
    for u in TAGS:
        row = []
        for a in (1, 1j):
            counts = rng.multinomial(TRIALS, [0.25] * 4)
            p = (1 + (a * u * z).real) / 2
            require(np.all((p >= 0) & (p <= 1)), "blank probability")
            hit = rng.binomial(counts, p)
            # Store blanks and the two nonblank outcomes, not just coincidences.
            other = rng.binomial(counts - hit, 0.5)
            row.append(np.stack([hit, other, counts - hit - other], axis=-1).tolist())
        table.append(row)
    return table


def decode(table):
    a = np.array(table, dtype=np.int64)
    require(a.shape == (4, 2, 4, 3) and np.min(a) >= 0, "bank layout")
    n = a.sum(axis=-1)
    require(np.all(n.sum(axis=-1) == TRIALS) and n.min() >= 2**30, "class size")
    y = 2 * a[:, :, :, 0] / n - 1
    # Undo the known four test tags only in the comparison of input and output.
    return np.mean(np.conj(TAGS)[:, None] * (y[:, 0] - 1j * y[:, 1]), axis=0)


def certify(table, ratio):
    """A rational error budget for every later free wait. No oscillator fit."""
    decode(table)  # Require complete banks before using their rational counts.
    # Exact rational conditional blank differences, including all input labels.
    m = []
    for b in range(4):
        x, y = [], []
        for row in table:
            x.append(2 * Q(row[0][b][0], sum(row[0][b])) - 1)
            y.append(1 - 2 * Q(row[1][b][0], sum(row[1][b])))
        re, im = (x[0] - x[1] + y[2] - y[3]) / 4, (y[0] - y[1] - x[2] + x[3]) / 4
        t = re * re + im * im
        m.append(Q(isqrt(t.numerator * 10**16 // t.denominator), 10**8))
    # 0.0003 for the quadratures, 0.0001 for an additional visibility error.
    v = min(m) - Q(4, 10000)
    require(0 < v <= 1, "one-record visibility")
    G = Q(ratio) * (1 - v) / v
    require(0 < G < Q(6, 100), "historical comparison")
    return {
        "first_visibility_lower": str(v),
        "weight_upper": str(G),
        "all_wait_floor": str(1 - G),
    }


def rounded(x):
    return np.round(x, 9).tolist()


def run(manifest):
    field, pairs, meta = native.preparation(native.LDC.resolve(), manifest)
    require([tuple(p["owners"]) for p in pairs] == list(PAIRS), "strict owners")
    require(all(p["displacement"] == 3 for p in pairs), "signed kicks")
    C = field.chart.C.toarray().astype(int)
    k = np.rint(6 * field.chart.area).astype(int)
    require(C.shape == (105, 27) and k.sum() == 240, "complete aperture")
    seams = [p["seam"] for p in pairs]
    pivots, moments = chart_bounds(C, k, seams)
    logz = history(C, k, seams)
    z = np.exp(logz)
    prev, _ = compare.read()
    np.testing.assert_allclose(prev, z[:, : len(prev[0])], atol=1e-9, rtol=0)
    rng = np.random.Generator(np.random.PCG64(SEED))
    data = []
    for i in range(3):
        scores = opt(z[i])
        scores_short = scores[:, :1025]
        bad = [np.flatnonzero(r < 0.94) for r in scores_short]
        checks = []
        for n in WAITS:
            shots = {}
            for label, signal in [
                ("release", z[i, n]),
                ("fresh_or_marked", np.zeros(4, dtype=complex)),
                ("isolated", np.repeat(z[i, n, 0], 4)),
                ("twice_kick", np.exp(4 * logz[i, n])),
            ]:
                table = sample(rng, signal)
                got = decode(table)
                require(np.max(abs(got - signal)) < 0.0003, "simulated signal")
                shots[label] = dict(counts=table, scores=rounded(opt(got)))
            checks.append(dict(wait=n, observed=shots, ideal=rounded(scores[:, n])))
        evidence = certify(checks[1]["observed"]["release"]["counts"], moments[i][2])
        require(scores[-1].min() > float(Q(evidence["all_wait_floor"])), "later bound")
        require(
            min(a["observed"]["release"]["scores"][2] for a in checks) < 0.939,
            "three-message control",
        )
        require(
            min(a["observed"]["twice_kick"]["scores"][3] for a in checks) < 0.94,
            "field coupling control",
        )
        data.append(
            dict(
                owners=PAIRS[i],
                seam=seams[i],
                moments=moments[i],
                certificate=evidence,
                first_below_094_through_1024=[
                    int(x[0]) if x.size else None for x in bad
                ],
                minima_through_1024=rounded(scores_short.min(axis=1)),
                banks=checks,
            )
        )
    draws = len(data) * len(WAITS) * 4 * 4 * 2
    risk = draws * 4 * 2 * exp(-2 * 2**30 * 1e-8)
    require(risk < 0.01, "99 percent simultaneous concentration")
    return dict(
        release=meta["release"],
        level=1,
        seed=meta["seed"],
        manifest_sha256=meta["manifest_sha256"],
        archive_sha256=meta["archive_sha256"],
        kernel=meta["ldc_sha256"],
        original=digest(compare.p.HERE / "records.json"),
        calibration=digest(HERE / "CALIBRATION.md"),
        design=digest(HERE / "DESIGN.md"),
        native_checks=controls.branch_checks(),
        data_kind="Simulated matched copies. Sharp archive supplies contacts and the detector is commissioned.",
        tags=["1", "-1", "i", "-i"],
        settings=["1", "i"],
        spectator_bits=["00", "10", "01", "11"],
        outcomes=["blank", "word 0", "word 1"],
        trials_per_setting=TRIALS,
        seed_pcg64=SEED,
        class_error="1/10000",
        simultaneous_failure_upper=round(risk + 1e-10, 10),
        minima_ldl=pivots,
        results=data,
    )


def compact(report):
    return json.dumps(report, ensure_ascii=False, separators=(",", ":")) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--offline",
        action="store_true",
        help="use the verified local sphere without the mounted manifest",
    )
    args = parser.parse_args()
    result = run(None if args.offline else native.MANIFEST)
    if args.write:
        with OUT.open("x") as stream:
            stream.write(compact(result))
    else:
        require(compact(result) == OUT.read_text(), "receipt changed")
    for t in result["results"]:
        print(
            t["owners"],
            float(Q(t["certificate"]["all_wait_floor"])),
            t["first_below_094_through_1024"],
        )
