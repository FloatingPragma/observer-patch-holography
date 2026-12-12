"""Test equal return gains under arbitrary changes of the two polarization frames."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import networkx as nx
import numpy as np
from delay_pair import camera, check_roots, need

HERE = Path(__file__).parent
S = 10**13


def floor_sqrt(x):
    return Q(isqrt(x.numerator * S * S // x.denominator), S)


def beats(roots, D):
    # For the phase arccos(1-k/18), sin is sqrt(k(36-k))/18.
    # Floor the radical at scale D. Derivative of phase < 1/6 on the brackets.
    need(10 * (roots[0][0] - 1) > 11 * D and roots[-1][0] + 1 < 9 * D, "Band")
    p = [(18 * D - x, isqrt(x * (36 * D - x))) for x, m in roots]
    pairs = sorted(
        (a * d - b * c, i, j)
        for i, (a, b) in enumerate(p)
        for j, (c, d) in enumerate(p)
        if i < j
    )
    denom = 324 * D * D
    distances = []
    for n, (v, i, j) in enumerate(pairs):
        if roots[i][1] == roots[j][1] == 1:
            distances.append(v - (pairs[n - 1][0] if n else 0))
            if n + 1 < len(pairs):
                distances.append(pairs[n + 1][0] - v)
    margin = Q(min(distances), denom) - Q(2, D)
    need(margin > Q(1, 10**10), "Overlapping simple-line beat")
    return len(pairs), len(roots), margin


def upper_weights(K, roots, D, real, imag):
    # Numerical vectors only propose integer directions. Certify each via
    # the residual against an isolated eigenvalue bracket.
    k, V = np.linalg.eigh(K)
    centres = [x for x, m in roots]
    gap = min(b - a - 2 for a, b in zip(centres, centres[1:]))
    seen = set()
    weights = []
    need(sum(a * a + b * b for a, b in zip(real, imag)) < 16 * S * S, "Probe norm")
    for val, vec in zip(k, V.T):
        x = min(centres, key=lambda z: abs(z / D - val))
        need(x not in seen, "Repeated component mode")
        seen.add(x)
        v = np.rint(S * vec).astype(np.int64)
        norm = sum(int(a) ** 2 for a in v)
        r = sum((D * int(b) - x * int(a)) ** 2 for a, b in zip(v, K @ v))
        # Sine of angle to the eigenline < 1e-6, including bracket uncertainty.
        need(r * 10**12 < gap * gap * norm, "Residual")
        re = sum(int(a) * b for a, b in zip(v, real))
        im = sum(int(a) * b for a, b in zip(v, imag))
        dot = floor_sqrt(Q(re * re + im * im, norm * S * S)) + Q(1, S)
        # Distance of aligned unit vectors <= sqrt(2) times sine.
        amp = dot + Q(6, 10**6)
        # k/(36 nu) = sqrt(k/(36-k))/6, increasing.
        gain = (floor_sqrt(Q(x + 1, 36 * D - x - 1)) + Q(1, S)) / 6
        weights.append((x, gain * amp**2))
    mult = dict(roots)
    singles = sorted((w for x, w in weights if mult[x] == 1), reverse=True)
    repeated = sum(w for x, w in weights if mult[x] > 1)
    return sum(singles[:2]) + repeated, sum(singles), repeated


def controls():
    # Positive control with two distinct rotating eigenphases and
    # duplicated wave shape. A fixed basis sees mixing.
    R = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    phases = np.array([0.41, 0.59, 0.48, 0.66])
    F = np.kron(np.eye(2), np.array([[0.6], [0.8]])) @ R

    def test(phi):
        history = [F.T @ (np.exp(-1j * phi * t)[:, None] * F) for t in range(13)]
        return max(abs(y[0, 1]) for y in history), max(
            np.ptp(np.linalg.svd(y, compute_uv=False)) for y in history
        )

    mix, equal = test(phases)
    _, split = test(phases + [0, 0, 0, 0.05])
    need(mix > 0.1 and equal < 1e-13 and split > 0.1, "Rotation controls")
    return dict(
        mixed_return=round(float(mix), 8),
        equal_gain_error_below=1e-13,
        perturbed_gap=round(float(split), 8),
    )


def main():
    chart, _, _, source, _, _, K, _, _ = camera()
    roots, D = check_roots(K)
    count, lines, margin = beats(roots, D)
    ids = sorted(nx.node_connected_component(nx.from_numpy_array(K), source))
    r = json.loads((HERE / "matched.json").read_text(), parse_float=Q)
    need(
        r["calibration"]["manifest_sha256"] == chart["manifest_sha256"]
        and len(ids) == 103
        and len(set(r["faces"])) == 100,
        "Same source and aperture",
    )
    # Exact decimal settings, rounded to a grid for the linear witness only.
    real = [0] * len(ids)
    imag = real.copy()
    low = high = Q(0)
    for i, (a, b) in zip(r["faces"], r["coefficients"], strict=True):
        real[ids.index(i)], imag[ids.index(i)] = round(S * a), round(S * b)
        l = floor_sqrt(a * a + b * b)
        low += l
        high += l + Q(1, S)
    need(Q(247, 10) < low < high < 25, "Controller normalization")
    sub = K[np.ix_(ids, ids)]
    two, total, repeated = upper_weights(sub, roots, D, real, imag)
    # Coefficient rounding below 1e-10 in norm. Gain below 0.1.
    need(
        two + Q(1, 10**10) < Q(186, 1000)
        and total + repeated + Q(1, 10**10) < Q(988, 1000),
        "Witness",
    )
    # q_5 = -4. For n>=7 use |q_n| <= 2^n/6.
    tail = 625 * (Q(16, 120 * 10**5) + Q(2, 5) ** 7 / (36 * 5040) / (1 - Q(2, 5) / 8))
    need(tail < Q(1, 1000), "Odd tail")
    threshold = Q(187, 1000) / 37**2
    absolute = Q(989, 1000) / 37**2
    lo = r["records"]["selected"]["interval"][0]
    need(lo > threshold, "Rate")
    need(
        r["comparison"] == 49
        and r["calibration"]["source"] == source
        and r["records"]["selected"]["coincidences"] == 639409
        and r["per_setting"] == 2**30,
        "Count calibration",
    )
    return dict(
        release=r["calibration"]["release"],
        manifest=chart["manifest_sha256"],
        lines=lines,
        simple=sum(m == 1 for x, m in roots),
        positive_pairs=count,
        beat_separation_lower=float(margin),
        two_plus_repeated_upper=float(two) + 1e-10,
        repeated_upper=float(repeated) + 1e-10,
        all_one_upper=float(total + repeated) + 1e-10,
        tail_upper=float(tail),
        rotation_rate_upper=float(threshold),
        observed_lower=float(lo),
        minimum_other_weight=float((lo - threshold) / (absolute - threshold)),
        controls=controls(),
    )


if __name__ == "__main__":
    import sys

    path = HERE / "rotating.json"
    result = json.dumps(main(), indent=2) + "\n"
    if "--write" in sys.argv:
        path.write_text(result)
    else:
        need(path.read_text() == result, "Receipt")
