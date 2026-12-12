"""Two receiver predictions from the same signed equal-visit sources."""

import argparse
from pathlib import Path
import json
from math import comb, exp, factorial, sqrt
from itertools import product

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import (
    acquire as src,
)

HERE = Path(__file__).resolve().parent
ERR = 0.0005
LIMIT = sqrt(6) - 2
TARGET = 0.447
PHASES = 12
PANEL = src.WAITS


def power(x):
    # Double until a pilot dark frequency (here rounded to 0.0001)
    # puts the all-positive port above the intended intensity.
    M = np.full(len(x), 2, dtype=int)
    while True:
        pilot = np.round(np.exp(-M * x / 2), 4)
        small = pilot > exp(-TARGET)
        if not small.any():
            break
        M[small] *= 2
    balance = 2 * np.floor(M * np.sqrt(TARGET / -np.log(pilot)) / 2).astype(int)
    assert np.all((0 < balance) & (balance <= M))
    return M, balance


def overlaps(W, R, n):
    # <arm_i | rotated arm_j> in the one-particle space, NOT Fock overlaps.
    return [[W @ (R ** (i - j + n)) for j in range(2)] for i in range(2)]


def power_dark(s, L, A, B, t, marked=False):
    # Signal retained at half intensity. Unobserved port carries overlap.
    z = np.sqrt(t[:, None] / 2) * np.exp(-2j * np.pi * np.arange(PHASES) / PHASES)
    u, v = np.exp(z * A[:, None]), np.exp(z * B[:, None])
    values = (abs(u) ** 2 + abs(v) ** 2) / 2
    if not marked:
        values -= (np.exp((L - s) / 2)[:, None] * u.conj() * v).real
        values /= (-np.expm1(L - s).real)[:, None]
    values *= np.exp(-s / 2 - t)[:, None]
    assert values.min() > -1e-9 and values.max() < 1 + 1e-9
    return values.mean(1)


def sharp_bounds(dark, blank, atten, vacuum=0.0, eps=ERR):
    tlo, thi = -np.log(blank + eps), -np.log(blank - eps)
    assert (tlo > 0).all() and (thi < LIMIT).all()
    u = thi**6 / sqrt(factorial(12))
    err = 2 * u / (1 - u)
    lo = (2 * ((dark - eps) / (blank + eps) - err) - 1 - vacuum - eps) / thi
    hi = 2 * ((dark + eps) / (blank - eps) + err - atten + eps) / tlo
    return np.maximum(lo, 0), np.minimum(np.minimum(1, 1 - vacuum + eps), hi)


def personal(s, L, marked=False):
    # Threshold cell counts for a single launch fanned equally to four cells.
    d = -np.expm1(L - s).real
    p = np.stack(
        [
            comb(4, k)
            * np.exp(-s)
            * (
                np.expm1(s / 4) ** k
                if marked
                else (np.expm1(s / 4) ** k - (np.expm1(L / 4) ** k).real) / d
            )
            for k in range(5)
        ]
    )
    np.testing.assert_allclose(p.sum(0), 1, atol=1e-9, rtol=0)
    return p


def pair_hist(s, L, H, marked=False):
    # The two signalled launches are independent. Optionally dephase the test.
    T = [[s, L], [L.conj(), s]]
    p = np.zeros((3, 3, len(s)))
    D = -2 * np.expm1(L - s).real
    for i, j, r, k in product(range(2), repeat=4):
        if marked and i != r:
            continue
        diag = T[i][r] + T[j][k]
        cross = H[i][k] + H[r][j].conj()
        a, b = np.expm1((diag + cross) / 4), np.expm1((diag - cross) / 4)
        for h, j2 in product(range(3), repeat=2):
            p[h, j2] += (
                (-1) ** (i + j + r + k) * comb(2, h) * comb(2, j2) * (a**h * b**j2).real
            )
    p *= np.exp(-2 * s) / (D * (2 if marked else D))
    assert p.min() > -1e-9
    np.testing.assert_allclose(p.sum((0, 1)), 1, atol=1e-9, rtol=0)
    return p


def score(p):
    A, B = p[1, 0] + p[0, 1], p[2, 0] + p[0, 2]
    C, M = p[1, 1], p[1, 2] + p[2, 1] + p[2, 2]
    return 3 * A - B - C + M


def pair_bounds(value, ref, signal, eps=ERR):
    # All bounds refer to a calibrated direction if the reference single is pure.
    # Independently, the numerator bounds the raw one-particle trace overlap.
    vac = signal[0] + ref[0] + 2 * eps

    def many(hist, k):
        return (hist[k:].sum(0) + eps) / (0.75 if k == 2 else 0.375)

    tail = many(ref, 3) + many(signal, 3) + many(ref, 2) * many(signal, 2)
    q = ref[1] - ref[2] / 3
    qlo, qhi = q - 4 * eps / 3, q + (ref[3] + ref[4]) / 3 + 4 * eps / 3
    assert np.min(qlo) > 0
    lo = (value - 4 * eps - tail - 3 * vac) / qhi
    raw_hi = value + 4 * eps + tail + vac
    return (
        np.maximum(0, lo),
        np.minimum(np.minimum(1, 1 - signal[0] + eps), raw_hi / qlo),
        raw_hi,
    )


def hom_bounds(p, ref, signal, eps=ERR):
    return pair_bounds(score(p), ref, signal, eps)[:2]


def summarize(level, data):
    t, c, area, _, strict, sha = src.chart(level)
    assert (
        sha == data["archive_sha256"] and data["manifest_sha256"] == src.PINS[level - 1]
    )
    rows = np.asarray(data["rows"])
    assert np.array_equal(rows[:, :2], t.seams)
    k, V = eigh((c.T @ c).toarray(), np.diag(area), driver="gvd")
    k, V = k[1:], V[:, 1:]
    R = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    live = np.flatnonzero(c.getnnz(axis=1))
    assert np.array_equal(live, np.flatnonzero(rows[:, 3]))
    W = (c[live] @ V) ** 2 / (36 * np.sqrt(k * (1 - k / 36)))
    s = W.sum(1)
    L = W @ R.conj()
    x = s - L.real
    D = -np.expm1(L - s).real
    np.testing.assert_allclose(D / 4, rows[live, 3] / src.UNIT, atol=1e-11, rtol=0)
    exact = np.exp(-s) * x / D
    np.testing.assert_allclose(exact, rows[live, 8] / src.UNIT, atol=1e-11, rtol=0)
    M, ell = power(x)
    t0 = x * ell**2 / (2 * M)
    cold = np.exp(-t0)
    calib = personal(s, L)
    # Phase-agnostic score envelope for independent equal-visit inputs.
    two = np.exp(-s) * (s * s - (L**2).real) / (2 * D)
    tail = 1 - exact**2 - 2 * exact * two
    common = pair_bounds(exact**2 - tail, calib, calib)[0]
    alpha = power_dark(s, L, x * 0, x * 0, x * 0)

    def scalar(v):
        return round(float(v), 10)

    def interval(v):
        return [scalar(v.min()), scalar(v.max())]

    def panel(lower, upper):
        return dict(
            low=interval(lower),
            max_upper=scalar(upper.max()),
            pass94=int(sum(lower > 0.94)),
            reject94=int(sum(upper < 0.94)),
        )

    note = dict(
        level=level,
        manifest=src.PINS[level - 1],
        addresses=len(rows),
        launching=len(live),
        sharp_histories=[int(M.min() * 2), int(M.max() * 2)],
        one_pair_intensity=interval(x),
        retained=interval(t0),
        mean_single_flag=scalar(sum(D / 4) / len(rows)),
        mean_simultaneous_pair_flag=scalar(sum((D / 4) ** 2) / len(rows)),
        native_flags=len(strict),
        eligible_flags=int(np.count_nonzero(rows[live, 2])),
        sharp={},
        pair={},
    )
    for n in PANEL:
        H = overlaps(W, R, n)
        # H_ij=<arm_i|rotated arm_j>. Rotated reference, fixed signal.
        a = (H[0][0] - H[0][1]).conj() / np.sqrt(2 * x)
        b = (H[1][0] - H[1][1]).conj() / np.sqrt(2 * x)
        frozen = exact * abs(a - b) ** 2 / (2 * x)
        dark = power_dark(s, L, a, b, t0)
        p = pair_hist(s, L, H)
        sharp = sharp_bounds(dark, cold, alpha)
        pair = hom_bounds(p, calib, calib)
        overlap = exact * frozen
        assert np.all(np.abs(score(p) - overlap) <= tail + 1e-9)
        pl = pair_bounds(overlap - tail, calib, calib)[0]
        _, ph, rhi = pair_bounds(overlap + tail, calib, calib)
        for lo, hi in [sharp, pair]:
            assert np.all(lo <= frozen + 1e-9) and np.all(hi >= frozen - 1e-9)
        label = "matched" if not n else str(n)
        for key, reading in [("sharp", sharp), ("pair", pair)]:
            note[key][label] = panel(*reading)
            if key == "pair":
                note[key][label]["any_phase"] = dict(
                    min_low=scalar(pl.min()),
                    max_upper=scalar(ph.max()),
                    max_overlap=scalar(min(1, rhi.max())),
                    max_principal_directions_squared=scalar(
                        min(1, (rhi / common**2).max())
                    ),
                )
            if n == 0:
                i = np.argmin(reading[0])
                note[key]["worst"] = dict(
                    owners=list(map(int, t.seams[live[i]])),
                    measured=scalar(reading[0][i]),
                )
                if key == "sharp":
                    note[key]["worst"].update(
                        arms=int(2 * M[i]),
                        sign_sum=int(ell[i]),
                        dark=[scalar(v[i]) for v in (np.exp(-x), cold, dark, alpha)],
                    )
                else:
                    note[key]["worst"].update(
                        histogram=p[:, :, i].round(11).tolist(),
                        single=calib[:, i].round(11).tolist(),
                    )
        if n == 0:
            marked = pair_hist(s, L, H, True)
            other = pair_hist(s, L, [[x * 0] * 2] * 2)
            note["pair"]["controls_upper"] = dict(
                orthogonal=scalar(max(hom_bounds(other, calib, calib)[1])),
                marked=scalar(max(hom_bounds(marked, calib, personal(s, L, True))[1])),
            )
            sham_0 = power_dark(s, L, x * 0, x * 0, x * 0, True)
            note["sharp"]["controls_upper"] = dict(
                orthogonal=scalar(
                    max(
                        sharp_bounds(power_dark(s, L, x * 0, x * 0, t0), cold, alpha)[1]
                    )
                ),
                marked=scalar(
                    max(
                        sharp_bounds(
                            power_dark(s, L, a, b, t0, True), cold, sham_0, np.exp(-s)
                        )[1]
                    )
                ),
            )
    return note


def run():
    source = src.HERE / "trials.json"
    d = json.loads(source.read_bytes())
    src.check_operations()
    flags = np.array([r[3] / src.UNIT for c in d["charts"] for r in c["rows"]])
    q = flags[flags > 0]
    copies = np.ceil(4 / q).astype(int)
    empty = (1 - q) ** copies
    at_least_two = 1 - empty - copies * q * (1 - q) ** (copies - 1)
    rates = dict(
        contacts=len(flags),
        nonbridge=len(q),
        flag_mean=float(flags.mean()),
        two_independent_flags_mean=float((flags**2).mean()),
        batch_range=[int(copies.min()), int(copies.max())],
        at_least_two_min=float(at_least_two.min()),
        two_staggered_batches_min=float(((1 - empty) ** 2).min()),
    )
    return dict(
        rates=rates,
        release=d["release"],
        trials_sha256=src.digest(source),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        error=ERR,
        levels=[summarize(i, s) for i, s in enumerate(d["charts"], 1)],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    result = run()
    path = HERE / "result.json"
    if opt.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_bytes())
    print(
        *[
            (r["level"], r["sharp"]["matched"], r["pair"]["matched"])
            for r in result["levels"]
        ],
        sep="\n",
    )
