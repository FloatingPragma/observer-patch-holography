"""Two routes to one field comparison and the times it predicts.

The first receiver uses just free responses on its own clock. The four
exit receivers add their phase counts with all timing information removed.
No measured circuit duration enters either reconstruction.
"""

import json
from itertools import combinations, pairwise, permutations
from math import exp, log, sqrt

import numpy as np

from . import pilot_reader as read
from .registration import HERE, digest

NAMES = read.NAMES
END = "AFEG"
OUT = [NAMES.index(k) for k in END]
CENTER = np.eye(4) - 0.25


def minimal_sets(g):
    """Preserve the full potential spread for every source pair."""
    field = g[:, :, None] - g[:, None, :]
    full = np.ptp(field, axis=0)
    winners = []
    for size in range(1, len(g) + 1):
        for sites in combinations(range(len(g)), size):
            if np.array_equal(np.ptp(field[list(sites)], axis=0), full):
                winners.append("".join(NAMES[i] for i in sites))
    return winners


def local(u):
    """The inverse is scaled by 98. Its two-sided certificate is exact."""
    z = read.integrated(u)
    g = -z.imag.astype(int)
    winners = minimal_sets(g)
    smallest = [w for w in winners if len(w) == len(winners[0])]
    assert smallest == ["".join(sorted(END))] and len(winners) == 8
    assert g.min() > -1000 and np.array_equal(g, g.T)
    # Only label order is fixed when sorting the selected sites for display.
    p4 = 4 * g[OUT] - g[OUT].sum(axis=0)
    assert not (p4 % 98).any()
    field = (p4 // 98).T / 4
    s = z.real[np.ix_(OUT, OUT)].astype(int)
    # Store twice the root-independent skew part, before taking differences.
    w2 = (s - s.T) / 98
    return field, w2, winners


def exit_prediction(u):
    """Predict the entire signed signal, with earlier positive trials removed."""
    q = u.copy()
    q[OUT] = 0
    y = u[OUT]
    all_hits = []
    for _ in range(48):
        all_hits.append(y)
        y = y @ q
    full = u[OUT] @ np.linalg.inv(np.eye(7) - q)
    return np.array(all_hits), full


def totals(counts, n):
    """The four terminals can discard the ages at collection time."""
    h = read.contrasts(np.sum(counts, axis=0), n)
    phases = np.round(h.sum(axis=0))
    if not np.all(abs(phases) == 1):
        raise ValueError("No phase identification from the exit sum")
    return h / phases, phases


def untimed(h):
    """Infer the field and clock circulation from four totals per input."""
    t = np.linalg.inv(np.eye(4) - CENTER @ h[:, OUT] @ CENTER) @ CENTER
    y = t @ (h - h[:, OUT[:1]])
    # Simultaneous component bound from the measured inverse and columns.
    gain = float(np.linalg.norm(t, 2))
    width = float(np.linalg.norm(y, axis=0).max())
    assert gain < 3.2 and width < 3.4
    delta = 0.0106
    error = sqrt(2) * 3.2 * delta * (sqrt(2) + 3.4) / (1 - 3.2 * delta)
    assert error < 0.25
    contrasts = y - y[:1]
    code = np.round(2 * contrasts.real) / 2 + 1j * np.round(contrasts.imag)
    if read.worst(contrasts - code) > error:
        raise ValueError("Unresolved terminal comparison")
    p = -(CENTER @ code.imag).T
    p -= p[OUT].mean(axis=0)  # put the four ends at zero mean
    x = code.real[:, OUT]
    # The symmetric endpoint contribution cancels in this difference.
    skew = x - x.T
    # The noise in 56 independent real totals is sub-Gaussian. Leave
    # .0001 of the norm bound for rounding and the late coherent tail.
    variance = 0.000000495
    q = 0.0105**2 / variance
    risk = exp((56 * (1 + log(q / 56)) - q) / 2)
    return (
        p,
        skew,
        {
            "comparison_error_bound": error,
            "inverse_norm": gain,
            "largest_column_norm": width,
            "peak_deviation_from_lattice": read.worst(contrasts - code),
            "total_radius": delta,
            "sampling_risk": risk,
            "before_rounding": (-(CENTER @ y.imag).T).tolist(),
        },
    )


def angle(p, i, j, k):
    a, b = p[[NAMES.index(j), NAMES.index(k)]] - p[NAMES.index(i)]
    return float(a @ b / np.linalg.norm(a) / np.linalg.norm(b))


def distances(p):
    dif = p[:, None, :] - p[None, :, :]
    return np.linalg.norm(dif, axis=2), np.ptp(dif, axis=2)


def clocks(p, w2):
    """Midpoint times in repeat units. Durations refer to successive reports."""
    _, ranges = distances(p)
    symmetric = (ranges + 1 - np.eye(len(p))) / 2
    out = {}
    for i, k in enumerate(END):
        skew = w2 - w2[:, i, None] - w2[i, None, :]
        assert np.max(abs(skew - np.rint(skew))) < 1e-12
        out[k] = symmetric[np.ix_(OUT, OUT)] + np.rint(skew) / 2
    return symmetric, out


def comparisons(p, w2):
    """Only here open the records of the two separate timing experiments."""
    file = HERE / "return_words.json"
    times = json.loads(file.read_bytes())
    sym, frames = clocks(p, w2)
    seven = {}
    for i, j in permutations(range(7), 2):
        word = NAMES[i] + NAMES[j]
        value = int(2 * sym[i, j])
        assert value == times["seven_clocks"][word][0]
        seven[word] = value
    outer = {}
    for k, t in frames.items():
        for letters, hist in times["by_clock"][k]["probability"].items():
            total = sum(t[END.index(a), END.index(b)] for a, b in pairwise(letters))
            assert total == next(i for i, v in enumerate(hist) if v != "0")
            outer[letters] = int(total)
    assert (len(seven), len(outer)) == (42, 60)
    return {"tape_sha256": digest(file), "seven": seven, "circuits": outer}


def describe(p):
    d, h = distances(p)
    gram = (p[OUT[1:]] - p[OUT[0]]) @ (p[OUT[1:]] - p[OUT[0]]).T
    assert (p.sum(axis=1) == 0).all() and np.linalg.det(gram) > 0
    return {
        "sites": NAMES,
        "axes": END,
        "locations": p.tolist(),
        "ranges_squared": np.round(d**2, 10).tolist(),
        "spreads": h.tolist(),
        "gram": gram.tolist(),
        "determinant": round(float(np.linalg.det(gram)), 8),
        "cosines": {
            j + "A" + k: angle(p, "A", j, k) for j, k in combinations("FEG", 2)
        },
    }


def run():
    tape = read.read()
    taps = read.contrasts(tape["calibration"], tape["attempts"])
    h, phases = totals(tape["exit_yes"], tape["attempts"])
    p, skew, check = untimed(h)
    hits = read.contrasts(tape["exit_yes"], tape["attempts"]) / phases
    errors = []
    for i in range(7):
        u, g, _ = read.recover(taps[:, i], i)
        assert np.array_equal(phases, g)
        q, w2, keep = local(u)
        assert np.array_equal(p, q)
        for f, r in zip(
            clocks(q, w2)[1].values(), clocks(p, skew)[1].values(), strict=True
        ):
            assert np.array_equal(f, r)
        predicted, full = exit_prediction(u)
        errors.append(read.worst(predicted - hits))
    assert max(errors) < read.EPS
    tail = float(np.linalg.norm(full - predicted.sum(axis=0)))
    assert tail < 0.00001
    check.update(
        {
            "measured_cosines": {
                j + "A" + k: angle(np.array(check["before_rounding"]), "A", j, k)
                for j, k in combinations("FEG", 2)
            },
            "norm_against_total": float(np.linalg.norm(full - h)),
            "max_component_exit_error": max(errors),
            "calculated_tail_norm": tail,
        }
    )
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "input_sha256": digest(read.FILE),
        "sufficient_sets": keep,
        "comparison": describe(p),
        "exit_test": check,
        "clocks": comparisons(p, skew),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
