"""Paired squared-report contrasts on the strict release and the Tang archive."""

import json
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from flint import acb_mat, arb, ctx

from . import native_echo as echo
from . import range_comparison as radio
from . import strand_clock as clock
from . import strand_motion as motion

SOURCE = radio.HERE / "native_echo.json"
I = np.eye(10)
# AB AC AD AE BC BD BE CD CE DE. Both contrasts annul the planar centres.
FIRST = I[2] - I[4]
SECOND = (I[1] + I[5] - I[0] - I[7]) / 2
CHECKS = (I[3] - I[6], I[8] - I[9])


def exchange(record, home, error):
    trits = np.array(record["samples"])
    V = echo.vectors(trits)
    ids, chain, _ = echo.identify(V, home, error)
    _, calibration = echo.resolve(chain, error, False)
    assert echo.affine_test(np.array(calibration["integer_steps"]))[
        "first_equals_third"
    ]
    X = V[np.argsort(ids)]
    paired, uncorrected = echo.squares(X)
    np.testing.assert_allclose(paired, record["D"], atol=1e-13, rtol=0)
    mean = X.mean(1)
    h = np.linalg.norm(X[:, 0] - X[:, 1], axis=1) / 2
    M = np.square(mean[:, None] - mean).sum(-1)
    depth = np.square(h[:, None] - h)
    np.testing.assert_allclose(M + depth, paired, atol=1e-12, rtol=0)
    out = []
    for r in (FIRST, SECOND):
        records = []
        for q in CHECKS:

            def cross(matrix, r=r, q=q):
                return float(-0.5 * r @ matrix @ q)

            # The mean and half-length together are 1-Lipschitz in the
            # endpoint RMS norm. Each contrast has l1 norm two.
            Z = np.column_stack((mean, h))
            allowance = (
                2 * error * (np.linalg.norm(r @ Z) + np.linalg.norm(q @ Z))
                + 4 * error**2
            )
            raw = cross(uncorrected)
            full = cross(paired)
            assert abs(raw - cross(M)) < 1e-12
            assert abs(full - raw - (r @ h) * (q @ h)) < 1e-12
            assert full > allowance and abs(raw) < allowance
            records.append(
                {
                    "mixed": full,
                    "additive": raw,
                    "from_width": float((r @ h) * (q @ h)),
                    "radius": float(allowance),
                }
            )
        out.append(records)
    return out


def bounds(read):
    u, v = read["mixed"], read["radius"]
    return (u - v, u + v)


def ratio_bounds(x, y):
    a, b = bounds(x)
    c, d = bounds(y)
    return c / b, d / a


def native():
    raw = json.loads(SOURCE.read_bytes())
    assert raw["source"]["run"] == "level202-r3000"
    records = {
        guide: {
            h: exchange(r, h, raw["vector_error"])
            for h, r in guide_rec["readings"].items()
        }
        for guide, guide_rec in raw["trials"].items()
    }
    scores = []
    for k in (0, 1):
        for left, right in (("A", "E"), ("E", "A")):
            x = records["birth"][left][k][0]
            y = records["birth"][right][1 - k][0]
            g = y["mixed"] / x["mixed"]
            lo, hi = ratio_bounds(x, y)
            tests = []
            norm_x, norm_y, dot = 0.0, 0.0, 0.0
            for guide, j in (("birth", 1), ("changed", 0), ("changed", 1)):
                X = records[guide][left][k][j]
                Y = records[guide][right][1 - k][j]
                x0, x1 = bounds(X)
                y0, y1 = bounds(Y)
                dot += x0 * y0
                norm_x += x1 * x1
                norm_y += y1 * y1
                L, H = ratio_bounds(X, Y)
                error = (1 - g * X["mixed"] / Y["mixed"]) ** 2
                ceiling = max((1 - lo / H) ** 2, (1 - hi / L) ** 2)
                assert ceiling < 1
                tests.append(
                    {
                        "guide": guide,
                        "pair": j,
                        "relative_mse": error,
                        "relative_mse_ceiling": ceiling,
                        "predicted": float(g * X["mixed"]),
                        "held": Y["mixed"],
                    }
                )
            scores.append(
                {
                    "sender": left,
                    "base": k,
                    "gain": g,
                    "interval": [lo, hi],
                    "checks": tests,
                    "held_cosine_lower": dot / (norm_x * norm_y) ** 0.5,
                }
            )
    return {
        "observations": records,
        "predictions": scores,
        "radius": raw["vector_error"],
        "failure": raw["probability_failure"],
        "source": raw["source"],
        "input": radio.digest(SOURCE),
    }


def diff(A, odd):
    # One label at a time. The 735 changes per split share measurements.
    B = A[0 if odd else 1 :: 2]
    i, j = np.triu_indices(len(B), 1)
    return (B[i] - B[j]).ravel()


def profiles(d, stations, start):
    low = np.take(d[start::2], stations, axis=2).astype(np.int64)
    high = np.take(d[start::2], [i + 4 for i in stations], axis=2).astype(np.int64)
    # The result is eight times the signed half difference of the means.
    z = (low * low - high * high).sum((0, 2))
    tol = (low + high).sum((0, 2)) + 2
    i, j = np.triu_indices(15, 1)
    out = []
    for k in (0, 1):
        v = tol[k::2]
        out.append((diff(z, k == 0), (v[i] + v[j]).ravel()))
    return out


def products(x, y):
    # Exact integer boxes including arbitrary half-unit changes to every range.
    a, u = [d.astype(object) for d in x]
    b, v = [d.astype(object) for d in y]
    c = a @ b
    dc = abs(a) @ v + abs(b) @ u + u @ v

    def norm(z, e):
        return np.maximum(0, abs(z) - e) @ np.maximum(0, abs(z) - e), (abs(z) + e) @ (
            abs(z) + e
        )

    return a @ a, b @ b, c, norm(a, u), norm(b, v), (c - dc, c + dc)


def evaluate(l, r):
    xx, _, xy, xb, _, cb = products(l[0], r[0])
    a, b, c, A, B, C = products(l[1], r[1])
    gain = Fraction(xy, xx)
    gs = [Fraction(y, x) for x in xb for y in cb]
    lo, hi = min(gs), max(gs)

    # Permit data perturbations at BOTH the calibration and validation visits.
    def ratio(g):
        return 1 + g * (g * a - 2 * c) / b

    def upper(g):
        worst = g * g * A[1] - 2 * g * (C[0] if g > 0 else C[1])
        return 1 + worst / (B[0] if worst > 0 else B[1])

    error = ratio(gain)
    ceiling = max(upper(lo), upper(hi))

    # A separate dimensionless test using no calibration columns. Bound
    # the normalized held product on both sides by integer comparisons.
    def floor_cosine(num, den):
        from math import isqrt

        u = 10**6 * abs(num)
        k = isqrt(u * u // den)
        if num >= 0:
            return k
        return -k - int(k * k * den != u * u)

    lower_dot = floor_cosine(C[0], A[1] * B[1] if C[0] >= 0 else A[0] * B[0])
    upper_dot = -floor_cosine(-C[1], A[1] * B[1] if C[1] <= 0 else A[0] * B[0])
    return {
        "held_cosine_interval": [lower_dot / 1e6, upper_dot / 1e6],
        "gain": float(gain),
        "uncertain_gain": [float(lo), float(hi)],
        "positive_gain": bool(lo > 0),
        "relative_mse": float(error),
        "relative_mse_ceiling": float(ceiling),
        "guaranteed": bool(lo > 0 and ceiling < 1),
        "unit_relative_mse": float(ratio(Fraction(1))),
        "unit_improves": bool(a < 2 * c),
        "flipped_relative_mse": float(ratio(-gain)),
    }


def comparisons(d):
    assert d.shape == (4, 30, 8, 7)
    assert (d > 0).all() and (d < 65535).all()
    results = []
    for i in (1, 2, 3):
        L = [0, i]
        R = sorted({0, 1, 2, 3} - set(L))
        for start in (0, 1):
            left = profiles(d, L, start)
            right = profiles(d, R, 1 - start)
            for k, v, m in [(L, left, right), (R, right, left)]:
                result = evaluate(v, m)
                result.update(
                    {
                        "input_pair": k,
                        "input_channels": [2 + start, 4 + start]
                        if k == L
                        else [3 - start, 5 - start],
                    }
                )
                results.append(result)
    return results


def external(records, data, base, positions):
    # Held reference used only for a distinct absolute-scale check.
    spacing = base[4:] - base[:4]
    assert np.all(spacing[:, :2] == 0) and np.ptp(spacing[:, 2]) == 0
    ref = 8 * spacing[0, 2] * diff(positions[:, :, 2], False)
    for result in records:
        obs = profiles(data, result["input_pair"], result["input_channels"][0] - 2)[1][
            0
        ]
        err = (ref - obs) @ (ref - obs)
        result["reference_as_input_mse"] = float(err / (obs @ obs.astype(float)))
        result["reference_as_output_mse"] = float(err / (ref @ ref))
    return records


def first_support():
    """Two terminal orderings per mixed contrast. Only the BC launch is strict."""
    sector, W, events, birth = motion.apparatus()
    sites = motion.NAMES
    W_position = np.array(motion.JOINT)[events, 0]
    launches = np.zeros((120, 10))
    for j in range(10):
        if sites[j] == "BC":
            launches[:, j] = birth.real
            continue
        row = np.zeros(5, dtype=int)
        row[list(motion.born.SITES[j])] = [4, 5]
        row[row == 0] = [2, 3, 1]
        launches[np.flatnonzero((W == row).all(axis=1)).item(), j] = 1
    groups = [np.flatnonzero(W_position == j).tolist() for j in range(10)]
    assert np.allclose(launches.T @ launches, np.eye(10))
    T = np.zeros((10, 10), int)
    reachable = launches != 0
    reached = np.eye(10, dtype=bool)
    lower = 1.0
    with ctx.workprec(160):
        U = clock.enclose(sector)
        P = acb_mat(
            [
                [
                    arb(int(np.sign(a))) / (arb(2).sqrt() if i == 4 else 1)
                    for i, a in enumerate(row)
                ]
                for row in launches
            ]
        )
        for visit in range(1, 4):
            P = U * P
            for layer in sector.layers:
                for contact in layer:
                    reachable |= reachable[sector.swaps[contact]]
            for i in range(10):
                for j in range(10):
                    if reached[i, j] or not reachable[groups[j], i].any():
                        continue
                    q = sum(abs(P[k, i]) ** 2 for k in groups[j])
                    assert q > arb(".00823")
                    lower = min(lower, float(q.lower()))
                    T[i, j] = visit
                    reached[i, j] = True
    assert reached.all()
    blocks = {}
    for i in range(1, 4):
        for j in range(i, 4):
            mask = (np.minimum(T, T.T) == i) & (np.maximum(T, T.T) == j)
            blocks[str(i) + str(j)] = [
                [-int((2 * u) @ mask @ v) for v in CHECKS] for u in (FIRST, SECOND)
            ]
    # Each integer is a coefficient in FOUR times the mixed contrast.
    assert blocks == {
        "11": [[0, 0], [-1, 0]],
        "12": [[0, -2], [1, -1]],
        "13": [[0, 0], [0, 0]],
        "22": [[0, 2], [0, 1]],
        "23": [[0, 0], [0, 0]],
        "33": [[0, 0], [0, 0]],
    }
    return {
        "sites": sites,
        "returns": T.tolist(),
        "first_rate_over": round(lower - 1e-7, 7),
        "prospective_trials_per_setting": 4096,
        "prospective_false_negative_bound": 90 * (1 - 0.00823) ** 4096,
        "four_times_coefficients": blocks,
    }


def report(archive):
    raw = radio.load_radio(archive)
    experiments = {key: comparisons(d) for key, d in raw.items()}
    with ZipFile(archive) as z:
        for key in raw:
            external(experiments[key], raw[key], *radio.target(z, key))
    return {
        "native": native(),
        "independent_onset": first_support(),
        "archive": radio.SHA,
        "dataset": "Tang et al. (2025) CC BY 4.0, https://doi.org/10.6084/m9.figshare.28121846.v1",
        "counts": {
            "frames": 480,
            "held_changes_per_test": 735,
            "panels_per_layout": 12,
        },
        "radio": experiments,
    }


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("archive", type=Path)
    print(json.dumps(report(parser.parse_args().archive), indent=1, allow_nan=False))
