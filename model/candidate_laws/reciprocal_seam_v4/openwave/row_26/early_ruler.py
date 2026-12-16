"""Early signed pilot ratios on the E,D guide clocks."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import mark_echo as source
from ..row_28 import guide_current as gc

OUT = Path(__file__).with_suffix(".json")


def infer(e, d):
    """Only the magnitudes of two successive replies per pilot."""
    a, b = (abs(pair[1] / pair[0]) ** 2 / 4 for pair in (e, d))
    u = sqrt((a + b) / 2 - 0.25)
    c = 0.5 + (a - b) / (4 * u)
    return c, 1 + (u - 0.5) / c


def enclosure(e, d, error=1e-6):
    def bounds(pair):
        x, y = abs(pair)
        assert min(x, y) > error
        return ((y - error) / (x + error)) ** 2 / 4, (
            (y + error) / (x - error)
        ) ** 2 / 4

    a, b = bounds(e), bounds(d)
    lo, hi = (sqrt((x + y) / 2 - 0.25) for x, y in zip(a, b, strict=True))
    c = [0.5 + t / (4 * u) for t in (a[0] - b[1], a[1] - b[0]) for u in (lo, hi)]
    assert min(c) > 0 and lo > 0.5
    return 1 + (lo - 0.5) / max(c), 1 + (hi - 0.5) / min(c)


def slopes(tape):
    """Vary the probability of the fixed unit trial, pooling before taking ratios."""
    d = len(tape) - 2
    reference = blank(d)
    derivatives = []
    for j in range(2):
        i = d - j
        r = tape[i : i + 2, j] / reference[i : i + 2, j]
        derivatives.append((d**2 + 1) / 2 * (r[1] - r[0]).real)
    a, b = derivatives
    return (a - b) / (2 * d), b + (2 - d) * a / d


def cycle(forward, reverse):
    """Directed pairs in order AB, BP, PA. Slopes in the recovered cell units."""
    odd = np.subtract(forward, reverse)
    even = np.add(forward, reverse) / 2
    return odd.sum(), (odd / [2, 3, 5]).sum(), even @ [1, 1, -1]


def one(state, angle):
    b = (1 - np.exp(-2j * angle)) / 2
    for p in (0, 1):
        links = state[p : len(state) - p].reshape(-1, 2, *state.shape[1:])
        links[:] = (1 - b) * links + b * links[:, ::-1]


def blank(distance, angle=gc.RATE):
    """Two separate pilots at the same relative stations."""
    size, start = gc.geometry(distance + 2)
    v = np.zeros((size, 2), complex)
    v[start : start + 4] = gc.PILOTS
    j = start + 2 * distance
    out = []
    for _ in range(distance + 2):
        out.append(np.sum(v[j : j + 4] * gc.PILOTS, axis=0))
        one(v, angle)
    return np.array(out)


def tagged(distance, angle=gc.RATE, stop=None):
    """Sum the half-differences on home returns over all tag appointments."""
    stop = 2 * distance + 1 if stop is None else stop
    size, start = gc.geometry(stop + 1)
    arm = slice(start, start + 2)
    mirror = start + 2 * distance
    v = np.zeros((size, 1), complex)
    v[arm, 0] = gc.E[:2]
    hits = []
    for age in range(stop + 1):
        trial = v.copy()
        # Column 0 is blank, one further column for each possible tag time.
        for j in range(age + 1):
            tagged_copy = trial[:, :1].copy()
            tagged_copy[mirror : mirror + 2] = -tagged_copy[mirror : mirror + 2][::-1]
            trial = np.column_stack((trial, tagged_copy))
            if j < age:
                one(trial, angle)
        r = gc.E[:2] @ trial[arm]
        hits.append(np.sum(r[0] - r[1:]) / 2)
    return np.asarray(hits)


def visit(v, w, p):
    """Propagate one colour 2 and the response with an extra colour 3."""
    a, b = (1 - 1j) / 2, (1 + 1j) / 2
    perm = np.arange(len(v))
    pairs = perm[p : len(v) - p].reshape(-1, 2)
    pairs[:] = pairs[:, ::-1]
    v = a * v + b * v[perm]
    idx = np.flatnonzero(perm != np.arange(len(v)))
    other = perm[idx]
    shared = a * w[idx, other] + b * w[other, idx]
    w = a * w + b * w[perm]
    w = a * w + b * w[:, perm]
    w[idx, other] = shared
    w[np.diag_indices(len(v))] = 0
    return v, w


def live(amplitudes, start, end):
    """Linear combination of fresh local kick and terminal-sign comparisons."""
    n = len(amplitudes)
    h = np.zeros((n, 2))
    h[start : start + 4] = gc.PILOTS
    v = amplitudes
    w = h[:, None, None, :] * v[None, :, :, None]
    w[np.diag_indices(n)] = 0
    mass = np.linalg.norm(amplitudes) ** 2
    out = []
    d = abs(start - end) // 2
    for j in range(d + 2):
        amp = np.einsum("yc,xycj->xj", v.conj(), w)
        out.append(np.sum(amp[end : end + 4] * gc.PILOTS, axis=0))
        if j < d + 1:
            for p in (0, 1):
                v, w = visit(v, w, p)
    return (np.array(out) + blank(d)) / (1 + mass)


def result(tape, d):
    e, h = tape[d : d + 2, 0], tape[d - 1 : d + 1, 1]
    assert np.max(abs(tape[:d, 0])) < 1e-12
    assert np.max(abs(tape[: d - 1, 1])) < 1e-12
    return {
        "E": gc.real_array(e, 10),
        "D": gc.real_array(h, 10),
        "cos2_and_distance": np.round(infer(e, h), 9).tolist(),
    }


def report():
    centre, origin, pulse, price = source.packet()
    out = {"sweep": centre, "source_score": round(float(price), 8)}
    out["first_taps_ABP"] = [1542, 1546, 1552]
    for d, angle in ((2, gc.RATE), (3, gc.RATE), (2, pi / 6)):
        row = result(blank(d, angle), d)
        echo = tagged(d, angle)
        assert abs(echo[:-2]).max() < 1e-12
        row["tag_half_differences_summed"] = gc.real_array(echo[-2:], 10)
        out[f"cells_{d}_{'native' if angle == gc.RATE else 'control'}"] = row
    # Hold the outer pair out of the inference. P may be on either side of B.
    left, right = (out[f"cells_{d}_native"]["cos2_and_distance"][1] for d in (2, 3))
    echo = tagged((out["first_taps_ABP"][2] - out["first_taps_ABP"][0]) // 2, stop=11)
    out["held_outer"] = {
        "candidates": [left + right, abs(left - right)],
        "echo_front": int(np.flatnonzero(abs(echo) > 1e-10)[0]),
        "echo_first_two": gc.real_array(echo[-2:], 12),
    }
    # Pad for all twelve further writes, including the spectator.
    routes = ("AB", "BP", "PA", "BA", "PB", "AP")
    index = dict(zip("ABP", (0, 4, 10), strict=True))
    for name, wave in (("E", pulse), ("D", pulse.T)):
        for way in ("AB", "BA") if name == "E" else routes:
            a, b = (index[k] for k in way)
            tape = live(
                np.pad(wave, ((14, 14), (0, 0))), origin + 14 + a, origin + 14 + b
            )
            row = result(tape, abs(a - b) // 2)
            row["slope_at_blank"] = np.round(slopes(tape), 9).tolist()
            out[f"live_{name}_{way}"] = row
    rates = [out[f"live_D_{way}"]["slope_at_blank"][1] for way in routes]
    out["D_offset_gain_triangle"] = np.round(cycle(rates[:3], rates[3:]), 9).tolist()
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
