"""Recover the ordinary conserved modular score from independent seam and whole-word banks."""

import math

from replay import LOG, Band


def walsh(values):
    """All binary-character expectations at once, including pair covariances."""
    result = list(values)
    size = 1
    while size < len(result):
        for start in range(0, len(result), 2 * size):
            for i in range(start, start + size):
                a, b = result[i], result[i + size]
                result[i], result[i + size] = a + b, a - b
        size *= 2
    return result


def solve(matrix, rhs):
    rows = [list(r) + [y] for r, y in zip(matrix, rhs, strict=True)]
    n = len(rows)
    for j in range(n):
        pivot = max(range(j, n), key=lambda r: abs(rows[r][j]))
        rows[pivot], rows[j] = rows[j], rows[pivot]
        assert abs(rows[j][j]) > 0.1
        c = rows[j][j]
        rows[j] = [v / c for v in rows[j]]
        for i in range(n):
            if i != j:
                k = rows[i][j]
                rows[i] = [a - k * b for a, b in zip(rows[i], rows[j], strict=True)]
    return [r[-1] for r in rows]


def pair_means(variant, positions):
    result = []
    for k in positions:
        p = variant["edges"][k]["pair"]
        result.append((p[0] + p[3] - p[1] - p[2]) / sum(p))
    return result


def calibrate(moments, masks):
    # Start from the uniform receiver word, without planted weights or data
    # from either held strain. PAIR masks are fixed by the physical seam list.
    n = 2048
    weights = [0.0] * len(masks)
    columns = [
        [1 - 2 * ((w & mask).bit_count() % 2) for mask in masks] for w in range(n)
    ]
    for _ in range(12):
        score = [
            sum(v * f for v, f in zip(weights, row, strict=True)) for row in columns
        ]
        odds = [math.exp(s) for s in score]
        norm = sum(odds)
        all_means = walsh([p / norm for p in odds])
        mapped = [all_means[mask] for mask in masks]
        residual = [a - b for a, b in zip(moments, mapped, strict=True)]
        if max(map(abs, residual)) < 7e-14:
            return weights, math.log(norm)
        cov = [
            [all_means[i ^ j] - all_means[i] * all_means[j] for j in masks]
            for i in masks
        ]
        weights = [u + v for u, v in zip(weights, solve(cov, residual), strict=True)]
    raise ValueError("measured pair score failed to reproduce ordinary moments")


def compare(d, x):
    ref = d["panels"][0]
    src = ref["variants"][0]
    loc = d["constrained_edges"]
    indices = [x["edges"].index(edge) for edge in loc]
    index = {i: k for k, i in enumerate(x["visible"])}
    masks = [(1 << index[i]) + (1 << index[j]) for i, j in loc]
    measured, logz = calibrate(pair_means(src, indices), masks)
    exact = ref["multipliers"]
    maxcal = max(abs(a - b) for a, b in zip(exact, measured, strict=True))
    counts = src["joint_sector"]
    n = sum(counts)
    whole = [-math.log(v / n) for v in counts]
    truth = [
        math.exp(
            sum(
                w * (1 - 2 * ((u & mask).bit_count() % 2))
                for w, mask in zip(exact, masks, strict=True)
            )
            - ref["log_partition"]
        )
        for u in range(2048)
    ]
    ref_error = max(
        -math.log1p(-(math.sqrt(2 * p * (1 - p) * LOG / n) + 2 * LOG / (3 * n)) / p)
        for p in truth
    )
    err_local = math.sqrt(2 * LOG * sum(w * w for w in measured) / x["offers"])
    err_full = (max(whole) - min(whole)) * math.sqrt(LOG / (2 * n))
    readouts = {}
    for panel in d["panels"]:
        name, t = panel["arm"], panel["t"]
        for v in panel["variants"]:
            if v["joint_sector"] is None:
                continue
            c = v["joint_sector"]
            score_word = sum(k * p for k, p in zip(whole, c, strict=True)) / sum(c)
            local_mean = pair_means(v, indices)
            score_local = logz - sum(
                k * p for k, p in zip(measured, local_mean, strict=True)
            )
            # Evaluate the held profile only to propagate first-stage score
            # calibration uncertainty; neither instrument is fitted to it.
            fixed = panel["multipliers"]
            raw = [
                math.exp(
                    sum(
                        w * (1 - 2 * ((u & mask).bit_count() % 2))
                        for w, mask in zip(fixed, masks, strict=True)
                    )
                    - panel["log_partition"]
                )
                + v["phase"] * (1 - 2 * (u.bit_count() % 2)) / 2048
                for u in range(2048)
            ]
            f = walsh(raw)
            moments = [f[mask] for mask in masks]
            readouts[name, t, v["phase"]] = (score_word, score_local, raw, moments)
    for name in ("pole", "belt"):
        for t in (1 / 32, 1 / 64):
            a, b = readouts[name, -t, 0], readouts[name, t, 0]
            dm = [(u - v) / (2 * t) for u, v in zip(b[3], a[3], strict=True)]
            dsum = sum(abs(u - v) / (2 * t) for u, v in zip(b[2], a[2], strict=True))
            actual = -sum(lam * g for lam, g in zip(exact, dm, strict=True))
            expected0, expected1 = ((b[k] - a[k]) / (2 * t) for k in range(2))
            width0 = err_full / t + ref_error * dsum
            width1 = err_local / t + sum(
                abs(x - y) * abs(g) for x, y, g in zip(exact, measured, dm, strict=True)
            )
            band0 = Band(expected0 - width0, expected0 + width0)
            band1 = Band(expected1 - width1, expected1 + width1)
            assert (
                band0.covers(actual)
                and band1.covers(actual)
                and band0.high < 0
                and band1.high < 0
            )
            print(
                "Independent conserved modular scores",
                name,
                t,
                "word",
                expected0,
                band0.pair(),
                "pair",
                expected1,
                band1.pair(),
            )
    print(
        "Ordinary maximum multiplier difference (ordinary pair bank vs design)", maxcal
    )
