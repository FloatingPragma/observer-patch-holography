"""Which prior information lets one Maxwell sign distinguish 729 preparations?"""

import json
from itertools import product
from math import exp

import numpy as np

from . import packet_weyl as app
from .outer_check import read
from .outer_echo import NAMES, SHOTS
from .registration import HERE, digest

PAIRS = [0, 7, 21, 8, 15]
CODES = np.array(list(product((-1, 0, 1), repeat=6)))


def spectrum(bank, g):
    # All projections on the grid. Exactly compare the gaps between
    # adjacent values for each real or imaginary forward calibration.
    k = np.array(g["allocation"], object)
    d = g["den"] * g["scale"]
    weights = d + 9 * g["steps"] * (CODES @ k.T)
    assert (weights > 0).all() and (weights.sum(axis=1) == 9 * d).all()
    values = weights @ bank[:50].T
    gaps = np.diff(np.sort(values, axis=0), axis=0).min(axis=0)
    row = int(np.argmax(gaps))
    return row, values[:, row], 9 * d, gaps[row]


def single(table, d, gap, y):
    # The one input is a binomial proportion, not one detector click.
    # Disjoint intervals after including calibration and trial noise.
    unit = d * app.D
    assert gap * 10**7 > 4 * unit
    order = np.argsort(table)
    z = table[order]
    obs = y * d
    loc = np.searchsorted(z, obs)
    a, b = np.maximum(loc - 1, 0), np.minimum(loc, len(z) - 1)
    left = abs(z[a] - obs)
    right = abs(z[b] - obs)
    pick = np.where(left <= right, a, b)
    residual = abs(z[pick] - obs)
    return CODES[order[pick]], np.array(residual / unit, float)


def continuous(c, y, g):
    # No list of options. On the affine family, recover six real offsets
    # from three complex means. Work on the integer grid for all residuals.
    R = np.array(g["allocation"], object)
    m = c @ R
    rhs = (9 * y - c.sum(1)[:, None]) * g["scale"]
    unit = g["scale"] * app.D
    scale = 10**10
    l = (
        np.rint(np.linalg.inv(np.array(m / unit, float)) * scale)
        .astype(np.int64)
        .astype(object)
    )
    defect = abs(np.eye(6, dtype=int).astype(object) * (scale * unit) - l @ m).sum(1)
    cost = abs(l).sum(1)
    # Each column of m carries all nine independent entry errors.
    gain = (max(defect) * 10**7 + max(cost) * int(abs(R).sum()) * app.D) / (
        unit * scale * 10**7
    )
    assert gain < 1
    # The unknown mixture is positive, so the residual costs only two
    # allowances, including uncertainty in the offset at the centre.
    radius = max((defect / (unit * scale)) * g["radius"] + cost * 2e-7 / scale) + 1e-12
    offsets = np.array((l @ rhs) / (9 * unit * scale), float).T
    return offsets, float(radius), float(gain)


def home(i, w, cohort, ext, lab, plan, g):
    bank, _, panels, _ = app.data(w, lab, i)
    rows = [j for k in PAIRS + [27 + 15] for j in [2 * k, 2 * k + 1]]
    c = bank[rows]
    rec = np.array(cohort, object)[:, i].reshape(-1, 12).T
    assert rec.max() <= app.N and rec.min() >= 0
    y = (rec - app.N // 2) * (2 * app.D // app.N)
    row, table, d, gap = spectrum(bank, g)
    assert row == 31 and rows[9] == row
    one, errors = single(table, d, gap, y[9])
    other, reversed_order = single(table, d, gap, y[11])
    possible = reversed_order <= 2 * app.EPS
    split = min(abs(y[9] - y[11])) / app.D
    assert max(errors) < 2 * app.EPS and split > 0.0062
    assert not np.any(np.all(one == other, axis=1) & possible)
    # Would an additional real reading detect the relabeling?
    k = np.array(g["allocation"], object)
    candidate = d // 9 + 9 * g["steps"] * (other @ k.T)
    real_gap = np.array(abs(candidate @ bank[30] - y[10] * d) / (app.D * d), float)
    still_possible = possible & (real_gap <= 2 * app.EPS)
    offsets, radius, gain = continuous(c[:6], y[:6], g)
    assert radius < g["radius"] / 2
    panel = panels[np.array(plan["certificate"]["late"]) + 26]
    late = (np.array(ext, object).T - SHOTS // 32) * 16
    # No use of the grid in either prediction of the other instrument.
    forward = app.solve(panel, late, 2e-8, c, y, app.EPS)
    reverse = app.solve(c[:8], y[:8], app.EPS, panel, late, 2e-8)

    def summary(r):
        return {
            k: r[k]
            for k in (
                "defect_bound",
                "entries",
                "largest_gap",
                "maximum_allowance",
                "fraction_spent",
            )
        }

    return (
        one,
        offsets,
        {
            "sign_index": row,
            "separation": gap / (d * app.D),
            "gap": max(errors),
            "reversed_min_gap": min(reversed_order),
            "fixed_label_difference": split,
            "false_matches": int(sum(possible)),
            "false_complex_matches": int(sum(still_possible)),
            "offset_radius": radius,
            "defect": gain,
            "from_electric": summary(forward),
            "from_maxwell": summary(reverse),
        },
    )


def make():
    keys = [
        "packet_grid",
        "packet_trials",
        "packet_filter_signs",
        "packet_weyl_signs",
        "packet_returns",
        "packet_map",
    ]
    g, r, s, w, p, m = map(read, keys)
    hashes = {k: digest(HERE / (k + ".json")) for k in keys}
    assert all(x["manifest_sha256"] == m["manifest_sha256"] for x in (g, r, s, w, p))
    assert (
        s["design"] == r["input"] == hashes["packet_grid"]
        and s["sequence"] == hashes["packet_trials"]
    )
    assert (
        s["calibration"] == hashes["packet_weyl_signs"] == app.PIN
        and w["base"] == hashes["packet_returns"]
    )
    assert (
        m["inputs"]["packet_returns"] == w["base"] and g["map"] == hashes["packet_map"]
    )
    assert (
        s["pairs"] == PAIRS
        and w["labels"] == NAMES
        and s["shots"] == w["trials"] == app.N
    )
    assert r["shots"] * 16 == SHOTS and w["words"][15] == [[3, 0.38], [5, 0.1]]
    pred = {}
    for i, h in enumerate("PW"):
        pred[h] = home(
            i, w, s["reports"], r["reports"][h], p["labs"][h], m["homes"][h], g
        )
    key = np.array(r["opened"])
    assert sorted(map(tuple, key)) == list(map(tuple, CODES))
    results = {}
    for h, (one, z, out) in pred.items():
        assert np.array_equal(one, key)
        resid = np.max(abs(z - g["radius"] * key))
        assert resid < out["offset_radius"]
        out.update(correct=len(key), offset_gap=resid)
        results[h] = out
    return {
        "manifest_sha256": m["manifest_sha256"],
        "inputs": hashes,
        "homes": results,
        "sign_sampling": 2
        * (729 * 12 * 2 + 19 * 2 * 108)
        * exp(-app.N * (2e-8) ** 2 / 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
