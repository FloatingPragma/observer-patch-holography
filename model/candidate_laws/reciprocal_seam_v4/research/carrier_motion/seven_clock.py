"""Clock calibration from the recorded unmonitored XABCDEY panels."""

import json
from hashlib import sha256
from itertools import combinations, pairwise, permutations
from math import exp

import numpy as np
from flint import acb, acb_mat, arb, ctx

from ...dynamics import Sector
from .local_strands import lower, upper
from .registration import HERE, digest
from .strand_clock import enclose

TAPS = {"P": (1, 5), "Q": (0, 3, 5)}
D = 0.00055
HOME = "XABCDEY"


def bounds(a, b=None):
    return [lower(a), upper(a if b is None else b)]


def complex_pair(z):
    return [float(z.real), float(z.imag)]


def load():
    a = json.loads((HERE / "strand_seven.json").read_bytes())
    f = json.loads((HERE / "field_seven.json").read_bytes())
    assert a["guide"] == f["guide"]
    assert all(a[k] == v for k, v in f["source"].items())
    assert digest(HERE / "strand_seven.json") == f["inputs"]["strand_seven.json"]
    return a, f


def sector(a):
    ids = a["guide"]
    seq = np.argsort([v[-1] for v in a["links"]])
    s = Sector(
        [(ids[i], ids[i + 1]) for i in seq], {x: int(x == ids[0]) for x in ids}, [0] * 6
    )
    W = np.array(s.words)[:, [s.owners.index(i) for i in ids]]
    np.testing.assert_array_equal(W, np.eye(7))
    assert [[int(seq[i]) for i in tier] for tier in s.layers] == [
        [0, 2],
        [1, 3],
        [4],
        [5],
    ]
    return s


def window(U, starts, launch=0):
    """Return probability matrix and isolated positive lines on a tagged window.

    Use a flint.acb_mat in detector order inside a ctx.workprec block.
    Each candidate returns Arb bounds. Its X detector amplitude is the
    product of the spectral weights. Check score error and aliasing per use.
    """
    d = U.nrows()
    starts = tuple(int(t) for t in starts)
    if len(starts) < 2 or len(starts) > d or len(set(starts)) != len(starts):
        raise ValueError("Require distinct stops within the number of tags")
    z, V = U.eig(right=True)
    w = [
        abs(V[launch, i]) ** 2 / sum(abs(V[t, i]) ** 2 for t in range(d))
        for i in range(d)
    ]
    keys = sorted(range(d), key=w.__getitem__, reverse=True)
    if not all(w[i] > w[j] for i, j in pairwise(keys)):
        raise ValueError("Unresolved launch weights")
    powers = [U**n for n in starts]
    Y = acb_mat([[abs(W[k, launch]) ** 2 for k in range(d)] for W in powers])
    dual = Y.inv() if len(starts) == d else Y.transpose() * (Y * Y.transpose()).inv()
    lines = []
    for a, b in combinations(range(d), 2):
        i, j = keys[a], keys[b]
        r = z[j] / z[i]
        f = r.arg()
        if not (w[j] > 0 and f > 0 and f < arb.pi()):
            continue
        g = (w[i] / w[j]).log()
        sep = min(abs(r - z[y] / z[x]) for x in keys for y in keys if (x, y) != (i, j))
        if not sep > 0:
            continue
        coeff = (dual * acb_mat([[r**n] for n in starts])).entries()
        lines.append(
            {
                "ranks": [a + 1, b + 1],
                "f": f,
                "g": g,
                "step": f / g,
                "sep": sep,
                "launch_line": w[i] * w[j],
                "score": coeff,
                "norm1": sum(abs(q) for q in coeff),
                "phase_chord": min(
                    abs(r**t - r**u) for t, u in combinations(starts, 2)
                ),
            }
        )
    return Y, lines


def calibrate(U):
    z, V = U.eig(right=True)
    norm = [sum(abs(V[t, i]) ** 2 for t in range(7)) for i in range(7)]
    w = [abs(V[0, i]) ** 2 / norm[i] for i in range(7)]
    keys = sorted(range(7), key=w.__getitem__, reverse=True)
    assert min(w) > D and all(w[x] - w[y] > 2 * D for x, y in pairwise(keys))
    # Positive modular direction on the matrix unit |i><j|, w_i>w_j.
    turns = [(z[y] / z[x]).arg() for x, y in combinations(keys, 2)]
    assert sum(q > 0 for q in turns) == 1 and sum(q < 0 for q in turns) == 20
    i, j = keys[1:3]
    ratio = z[j] / z[i]
    angle = ratio.arg()
    assert angle > 0 and 6 * angle < arb.pi()
    g = (w[i] / w[j]).log()
    g_min = ((w[i] - D) / (w[j] + D)).log()
    g_max = ((w[i] + D) / (w[j] - D)).log()
    others = [z[y] / z[x] for x, y in permutations(keys, 2) if (x, y) != (i, j)]
    sep = min(abs(ratio - q) for q in [1, *others])
    # The translated threshold detector (sites B through Y) sees the line.
    c = (
        V[0, i]
        * V[0, j].conjugate()
        * sum(V[t, i].conjugate() * V[t, j] for t in range(2, 7))
        / (norm[i] * norm[j])
    )
    assert sep > 0 and abs(c) > 0.03737
    # No common extension of this modular return to the leading mode.
    x = keys[0]
    mismatch = abs(z[i] / z[x] - acb(0, angle / g * (w[x] / w[i]).log()).exp())
    assert mismatch > 1
    Y = acb_mat([[abs((U**n)[k, 0]) ** 2 for k in range(7)] for n in range(7)])
    det = abs(Y.det())
    assert det > 0
    b = (Y.inv() * acb_mat([[ratio**n] for n in range(7)])).entries()
    norm1 = sum(abs(q) for q in b)
    spread = max(abs(a - r) for a, r in combinations(b, 2))
    # Scores represent the phase only on the seven specified translates.
    outside = sum(abs((U**7)[k, 0]) ** 2 * b[k] for k in range(7))
    assert abs(outside) > 1.19
    # A signed phase at X after one return would test U against conjugate U.
    kicks = [abs((U**2)[0, 0] + (acb(0, s) - 1) * U[0, 0] ** 2) ** 2 for s in [1, -1]]
    assert kicks[0] - kicks[1] > 0.518
    forecast = [sum(Y[n, k].real for k in range(2, 7)) for n in range(7)]
    gap = min(q - p for p, q in pairwise(forecast))
    assert gap > 0.01327
    out = {
        "modes_by_decreasing_weight": [2, 3],
        "weights": [float(w[r]) for r in keys],
        "Heisenberg_phase": bounds(angle),
        "gap": bounds(g),
        "gap_from_launch_test": bounds(g_min, g_max),
        "step": bounds(angle / g),
        "step_from_launch_test": bounds(angle / g_max, angle / g_min),
        "threshold_forecast": [float(t) for t in forecast],
        "threshold_increment_lower": lower(gap),
        "line_chord_separation_lower": lower(sep),
        "line_coefficient": complex_pair(c),
        "third_mode_mismatch_lower": lower(mismatch),
        "window_determinant_lower": lower(det),
        "score": [complex_pair(q) for q in b],
        "score_norm_one_upper": upper(norm1),
        "score_diameter_upper": upper(spread),
        "return_seven_control": complex_pair(outside),
        "X_after_i_and_minus_i_forecast": [float(t) for t in kicks],
    }
    return out, Y, b, angle, g, g_min, g_max


def mask(home, row):
    """Private names are hashes of the local histograms, never a time key."""
    names = {
        sha256((home + json.dumps(t)).encode()).hexdigest()[:10]: t
        for t in row["releases"]
    }
    if len(names) != 7:
        raise ValueError("Seven distinct records required")
    return dict(sorted(names.items()))


def read(home, pilot, records, den, n):
    def label(x):
        return tuple(x[j] for j in TAPS[home])

    bins = {label(x): k for k, x in enumerate(pilot)}
    assert len(bins) == 7
    threshold = lambda x: 6 * abs(x[1]) > den
    assert list(map(threshold, pilot)) == [False, False, True, True, True, True, True]
    terminal = {}
    ticks = {}
    for key, t in records.items():
        freq = [0] * 7
        tick = 0
        for x, c in t:
            freq[bins[label(x)]] += c
            tick += c * threshold(x)
        assert sum(freq) == n
        terminal[key] = freq
        ticks[key] = tick / n
    return terminal, ticks


def decode(counts, n, b, angle, g, g_min, g_max, eps):
    # The rate error applies before multiplication by the score.
    noise = sum(abs(q) for q in b) * eps
    prep = max(abs(a - r) for a, r in combinations(b, 2)) * D
    assert noise + prep < 0.024
    arc = noise.asin()
    broad = (noise + prep).asin()
    dates = {}
    for key, h in counts.items():
        r = sum(q * t for q, t in zip(b, h, strict=True)) / n
        # Direct complex comparison. No time order or private alias is used.
        hits = [j for j in range(7) if abs(r - acb(0, angle * j).exp()) < noise + prep]
        if len(hits) != 1:
            raise ValueError("Ambiguous phase or off-window observation")
        idx = hits[0]
        phi = r.arg()
        if idx == 0:
            assert h[0] == n
            sharp = wide = [0, 0]
        else:
            sharp = bounds((phi - arc) / g, (phi + arc) / g)
            wide = bounds((phi - broad) / g_max, (phi + broad) / g_min)
        dates[key] = {
            "index": idx,
            "score": complex_pair(r),
            "phase": float(phi),
            "sharp": sharp,
            "tested": wide,
        }
    if sorted(v["index"] for v in dates.values()) != list(range(7)):
        raise ValueError("Missing stop")
    return dates


def panel(home, a, cal, Y, b, angle, g, g_min, g_max, eps):
    row = a["arms"][home]
    n = a["shots"]
    records = mask(home, row)
    counts, ticks = read(home, row["pilot"], records, a["den"], n)
    dates = decode(counts, n, b, angle, g, g_min, g_max, eps)
    order = sorted(ticks, key=ticks.__getitem__)
    if min(ticks[q] - ticks[p] for p, q in pairwise(order)) <= 2 * eps:
        raise ValueError("Unresolved order")
    assert [dates[t]["index"] for t in order] == list(range(7))
    # Check the simple monotone threshold at both panels.
    residual = max(
        abs(ticks[t] - cal["threshold_forecast"][j]) for j, t in enumerate(order)
    )
    wrong = min(
        abs(ticks[t] - q)
        for j, t in enumerate(order)
        for i, q in enumerate(cal["threshold_forecast"])
        if i != j
    )
    assert residual < eps and wrong > 0.0128
    # Hold a separate physical tap out of the score at each end.
    if home == "P":
        assert 0 not in TAPS[home]
        levels = {row["pilot"][i][0] for i in [2, 5, 6]}
        held = {
            t: sum(v for x, v in r if x[0] in levels) / n for t, r in records.items()
        }
        expected = [sum(float(Y[j, i].real) for i in [2, 5, 6]) for j in range(7)]
        hit = max(abs(held[t] - expected[j]) for j, t in enumerate(order))
        miss = min(
            abs(held[t] - r)
            for j, t in enumerate(order)
            for i, r in enumerate(expected)
            if i != j
        )
    else:
        assert 1 not in TAPS[home]
        held = ticks
        hit, miss = residual, wrong
    assert hit < eps and miss > 0.0128
    err = max(
        abs(arb(v) / n - Y[j, i].real)
        for j, t in enumerate(order)
        for i, v in enumerate(counts[t])
    )
    assert err < eps
    return {
        "order": order,
        "tag_to_index": {k: v["index"] for k, v in dates.items()},
        "score_taps_zero_based": TAPS[home],
        "records": dates,
        "threshold": ticks,
        "held": {"rates": held, "max_error": hit, "nearest_wrong": miss},
        "threshold_max_error": residual,
        "nearest_wrong": wrong,
        "position_max_error": upper(err),
        "intervals": [dates[t]["sharp"] for t in order],
        "tested_intervals": [dates[t]["tested"] for t in order],
    }, counts


def joint(panels, name, step):
    x, y = [p[name] for p in panels.values()]
    out = [[max(q[0], r[0]), min(q[1], r[1])] for q, r in zip(x, y, strict=True)]
    assert all(a <= j * step[0] <= j * step[1] <= b for j, (a, b) in enumerate(out))
    assert all(q[1] < r[0] for q, r in pairwise(out))
    return out


def make():
    a, f = load()
    n = a["shots"]
    eps = f["eps"]
    risk = 238 * exp(-2 * n * (eps - 1e-10) ** 2) + 2 * exp(-n * (D**2 - 1e-10))
    assert risk < 0.001
    with ctx.workprec(192):
        out = calibrate(enclose(sector(a)))
        cal = out[0]
        panels = {}
        for h in TAPS:
            p, counts = panel(h, a, *out, eps)
            # The source's chronological count arrays are used only as a key check.
            assert [counts[k] for k in p["order"]] == f["panels"][h]["counts"]
            panels[h] = p
        return {
            "source": f["source"],
            "guide": a["guide"],
            "inputs": {
                name: digest(HERE / name)
                for name in ("strand_seven.json", "field_seven.json")
            },
            "scope": "2a to 2b. Reanalysis of terminal counts. Signed gate law, complete returns 0..6, cycle average on one spectral pair.",
            "shots": n,
            "eps": eps,
            "launch_trace_distance": D,
            "failure_upper": risk,
            "step": cal["step"],
            "consensus": joint(panels, "intervals", cal["step"]),
            "tested_consensus": joint(panels, "tested_intervals", cal["step"]),
            "calibration": cal,
            "panels": panels,
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
