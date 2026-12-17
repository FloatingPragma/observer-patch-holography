"""2a to 2b. A stationary guided clock, a signed return, and what fixes the rate."""

import json
from hashlib import sha256
from itertools import combinations, permutations

import networkx as nx
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .rail_transfer import EPS, SITES, unpack
from .registration import HERE, digest

MARGIN = 1e-9


def dates(lag, e):
    """Every directed shift is tried. No launch key or prescribed sample spacing."""
    packets = sliding_window_view(lag[:, 5:], 17, axis=1)
    raw = packets[:, :, :16]
    spans = np.ptp(raw, axis=-1)
    if spans.min() <= 2 * e:
        raise ValueError("Unresolved interval")
    code = (raw - raw.min(-1)[..., None]) / spans[..., None]
    radius = 2 * e * (1 / spans.min() + 1 / spans[:, 0].min())
    alias = [sha256(r[0].astype("<f8").tobytes()).hexdigest()[:10] for r in raw]
    if len(set(alias)) != 11:
        raise ValueError("Duplicate reading")
    order = np.argsort(alias)
    t = np.zeros((11, 11), int)
    miss = held = held_ratio = 0.0
    wrong = 2.0
    for left, right in combinations(order, 2):
        choices = []
        for i, j in [(left, right), (right, left)]:
            for pol in [1, -1]:
                y = code[j, 0] if pol > 0 else 1 - code[j, 0]
                dist = abs(code[i] - y).max(-1)
                ok = dist < radius + MARGIN
                wrong = min(wrong, dist[~ok].min(initial=2.0))
                for n in np.flatnonzero(ok):
                    choices.append((i, j, n, dist[n]))
        if len(choices) != 1 or choices[0][2] == 0:
            raise ValueError("No single directed gap")
        i, j, n, diff = choices[0]
        t[i, j] = n
        t[j, i] = -n
        miss = max(miss, diff)
        # Predict the next reading in the local affine calibration.
        x, y = packets[i, n], packets[j, 0]
        a, b = x[:16].argmin(), x[:16].argmax()
        s = (x[16] - x[a]) / (x[b] - x[a])
        bound = (
            e
            * (1 + abs(1 - s) + abs(s))
            * (1 + (spans[j, 0] + 2 * e) / (spans[i, n] - 2 * e))
        )
        residual = abs(y[16] - ((1 - s) * y[a] + s * y[b]))
        held = max(held, residual)
        held_ratio = max(held_ratio, residual / bound)
    p = t.max(0)
    assert np.array_equal(t, p[None, :] - p[:, None])
    assert held_ratio < 1 and miss < radius and wrong > radius
    return p, {
        "directed_trials_per_pair": 4 * raw.shape[1],
        "dates": {alias[i]: int(p[i]) for i in order},
        "radius": float(radius),
        "largest_miss": float(miss),
        "nearest_alternative": float(wrong),
        "held_miss": float(held),
        "held_fraction": float(held_ratio),
    }


def echo(powers, x, y, m, n):
    """Componentwise signed response, with an arbitrary phase on colour two."""
    g = powers[n, :, x]
    h = g.conjugate() * powers[n - m, :, y] * powers[m, y, x]
    return abs(g) ** 2 - h, h


def identify(powers, eps, weights, obs, radius):
    """Unknown reflector, turn, stop and any unit complex phase."""
    candidates = []
    for n in range(2, 11):
        for m in range(1, n):
            for y in range(1, 11):
                b, h = echo(powers, 0, y, m, n)
                b, h = b @ weights, h @ weights
                r = abs(abs(obs - b) - abs(h))
                candidates.append((r, n, m, y, b, h))
    fits = [c for c in candidates if c[0] <= 2 * c[1] * eps + radius]
    if len(fits) != 1:
        raise ValueError("Unknown or ambiguous phase return")
    r, n, m, y, b, h = fits[0]
    limit = 2 * n * eps + radius
    if abs(h) <= limit:
        raise ValueError("No resolved reflected signal")
    phase = (obs - b) / h
    phase /= abs(phase)
    return (n, m, y, phase), {
        "receiver": SITES[y],
        "turn": m,
        "stop": n,
        "phase": [float(phase.real), float(phase.imag)],
        "phase_chord_error": float((limit + r) / abs(h)),
        "hypotheses": len(candidates),
        "observed": [float(obs.real), float(obs.imag)],
        "miss": float(r),
        "next": float(sorted(c[0] for c in candidates)[1]),
        "max_allowance": 20 * eps + radius,
    }


def blind(raw, unit, powers, eps):
    C = np.array(raw["calibration"]) / unit
    assert np.max(abs(C)) <= 1
    x = np.array(raw["withheld"]) / unit
    z = x[0] + 1j * x[1]
    # Only the fourth actual complex comparison is used for the decision.
    (n, m, i, phase), out = identify(powers, eps, C[:, 3], z[3], 4 * EPS)
    base, h = echo(powers, 0, i, m, n)
    pred = (base + phase * h) @ C
    err = 2 * n * eps + 4 * EPS + out["phase_chord_error"] * abs(h @ C)
    residual = abs(z - pred)
    assert (residual <= err).all()
    out["other_ten_miss"] = float(np.delete(residual, 3).max())
    out["other_ten_bound"] = float(np.delete(err, 3).max())
    # This check reuses the raw scores. The exact signed vector has l1 norm ≤ 1.
    inv = np.linalg.inv(C)[:, 0]
    key, local = identify(
        powers, eps, np.eye(11)[0], z @ inv, 4 * EPS * abs(inv).sum() + 1e-11
    )
    assert key[:3] == (n, m, i)
    assert (SITES[i], m, n) == ("J", 3, 7) and abs(phase - 1j) < out[
        "phase_chord_error"
    ]
    return {"one_score": out, "G_component": local}


def routes(powers, eps, chart):
    """Certify the first changed signal using the tree lower bound on its date."""
    tree = nx.Graph()
    tree.add_edges_from(chart["contacts"])
    assert nx.is_tree(tree) and len(tree) == 11
    first = np.zeros((11, 11), int)
    lower = []
    for i, j in permutations(range(11), 2):
        resolved = abs(powers[:, j, i]) - eps * np.arange(len(powers))
        m = int(np.flatnonzero(resolved > MARGIN)[0])
        first[i, j] = m
    times = first + first.T
    distances = np.array(
        [[nx.shortest_path_length(tree, i, j) for j in range(11)] for i in range(11)]
    )
    if not np.array_equal(times, distances + np.ones((11, 11)) - np.eye(11)):
        raise ValueError("No certified saturation of the path bound")
    G = {}
    for i, j in permutations(range(11), 2):
        m, n = first[i, j], times[i, j]
        _, h = echo(powers, i, j, m, n)
        size = float(abs(h[i]) - 2 * n * eps - MARGIN)
        lower.append(size)
        if i == 0:
            G[SITES[j]] = {"turn": int(m), "return": int(n), "contrast_floor": size}
    assert min(lower) > 0
    # Route-length coefficient and station lags. Fit the first spanning set,
    # then test the unused pairs. Lags need not be positive in the inversion.
    pairs = list(combinations(range(11), 2))
    rows = np.array(
        [[distances[i, j], *(np.eye(11)[i] + np.eye(11)[j])] for i, j in pairs]
    )
    test = np.array([times[i, j] for i, j in pairs])
    train = []
    for k in range(len(rows)):
        if np.linalg.matrix_rank(rows[train + [k]]) > len(train):
            train.append(k)
    assert len(train) == 12
    fitted = np.linalg.solve(rows[train], test[train])
    assert np.max(abs(rows @ fitted - test)) < 1e-12
    # Four appointments whose sums agree while the material chords disagree.
    i, j, k, l = [SITES.index(q) for q in "GJCA"]
    x = np.asarray(chart["sites"])
    chord = np.linalg.norm(x[:, None] - x, axis=-1)

    def rectangle(a):
        return a[i, k] + a[j, l] - a[i, l] - a[j, k]

    defect = rectangle(chord) - 8 * chart["radius"]
    assert rectangle(times) == 0 and defect > 0.63
    return {
        "from_G": G,
        "minimum_contrast": min(lower),
        "first": first.tolist(),
        "fitted_pairs": [SITES[pairs[j][0]] + SITES[pairs[j][1]] for j in train],
        "per_edge": float(fitted[0]),
        "lags": fitted[1:].tolist(),
        "held_pairs": len(rows) - len(train),
        "chord_exclusion": float(defect),
    }


def clock_bounds(ts, p, step):
    """The clock packet list is in increasing phase order."""
    intervals = np.asarray(ts)
    ticks = np.sort(p)
    gaps = intervals[1:] / ticks[1:, None]
    s = [float(max(step[0], gaps[:, 0].max())), float(min(step[1], gaps[:, 1].min()))]
    assert 0 < s[0] < s[1]
    return {
        "step": s,
        "one_A_echo_in_modular_units": [2 * x for x in s],
        "A_echo_units_per_modular_unit": [0.5 / s[1], 0.5 / s[0]],
    }


def make():
    names = (
        "rail_transfer",
        "rail_space",
        "rail_interference",
        "rail_clock",
        "rail_lags",
        "rail_elapsed",
    )
    t, g, f, c, l, a = (json.loads((HERE / (s + ".json")).read_bytes()) for s in names)
    hashes = {s + ".json": digest(HERE / (s + ".json")) for s in names}
    assert t["source"] == g["source"] == a["source"]
    assert all(l[k] == f[k] == v for k, v in t["source"].items())
    for key in ("rail_lags.json", "rail_interference.json", "rail_clock.json"):
        assert hashes[key] == t["inputs"][key]
    assert (
        l["shots"] == a["shots"]
        and hashes["rail_lags.json"] == a["inputs"]["rail_lags.json"]
    )
    out = {}
    for h in "PQ":
        reader = t["panels"][h]
        U = unpack(reader["operator"])
        powers = np.array([np.linalg.matrix_power(U, k) for k in range(11)])
        eps = reader["operator_error"] + 1e-11
        p, shifts = dates(np.array(l["panels"][h]) / l["shots"], a["rate_error"])
        # Match the same lag histories in the separate spectral clock analysis.
        row_hash = [
            sha256((h + json.dumps(row)).encode()).hexdigest()[:12]
            for row in l["panels"][h]
        ]
        assert [row_hash[j] for j in np.argsort(p)] == c["panels"][h]["order"]
        assert np.array_equal(np.sort(p), np.arange(11))
        out[h] = {
            "alignment": shifts,
            "blind": blind(f["panels"][h], f["unit"], powers, eps),
            "circuits": routes(powers, eps, g["panels"][h]),
            "clock": clock_bounds(c["panels"][h]["times"], p, reader["clock"]["step"]),
        }
    lo = max(z["clock"]["step"][0] for z in out.values())
    hi = min(z["clock"]["step"][1] for z in out.values())
    assert 0 < lo < hi
    # One G-A-G flight defines a unit for the stationary operational clock.
    # The independent spectral interval checks retain their measured dates.
    stamps = {}
    blind_turn = out["P"]["blind"]["one_score"]
    for role in ("turn", "stop"):
        i = blind_turn[role]
        assert i == out["Q"]["blind"]["one_score"][role]
        assert max(i * lo, c["consensus"][i][0]) <= min(i * hi, c["consensus"][i][1])
        stamps[role] = {"echo_units": i / 2, "modular": [lo * i, hi * i]}
    return {
        "source": t["source"],
        "signed_marks": stamps,
        "inputs": hashes,
        "scope": "2a and 2b. Colour response at expectation precision. Independent lag trials. Stationary closed material routes as a clock. No null propagation or universal clock assumed.",
        "panels": out,
        "modular_step": [lo, hi],
        "A_echo_units_per_modular_unit": [0.5 / hi, 0.5 / lo],
        "sampling_failure_upper": a["failure_upper"] + c["failure_upper"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
