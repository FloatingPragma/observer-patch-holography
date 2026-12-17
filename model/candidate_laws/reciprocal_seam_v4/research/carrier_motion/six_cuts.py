"""Infer the curvature scale from fifteen surface readings and test extra cuts.

Only the instrument uses delay settings. The reader takes real reciprocal
correlations, with no coordinates or chosen curvature as inputs.
"""

import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ...openwave.row_28 import surface_readout as sky

DATA = Path(sky.__file__).parent
MANIFEST = DATA.parent / "slice202/receipts/level202-r13952/manifest.json"
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
# tree_volume.find(4077605815), visits cross-checked against member_duration.
KEY = ([[0, 1], [2, 4], [3, 5], [0, 2], [4, 5]], "DADDAA", [3, 4, 0, 1, 2])
SIX = [0, 1, 2, 3, 4, 7]
BASES = [SIX[:5], SIX[:4] + [7]]
HOLD = [5, 6]
N = 1024
ERR = 1e-9


def settings():
    e, f, g = np.eye(3)
    o = np.zeros(3)
    return np.column_stack(
        ((3 + 2 * np.arange(8)) / 20, np.array([o, e, f, g, o, -e, -e / 2, o]) / 20)
    )


def source():
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    assert sha(MANIFEST) == PIN
    info = json.loads(MANIFEST.read_bytes())
    member = DATA.parent / "row_26/member_duration.json"
    home = json.loads(member.read_bytes())
    assert home["manifest_sha256"] == PIN and home["group"] == 4077605815
    assert home["visits"] == [KEY[0][i] for i in KEY[2]]
    reg = json.loads(sky.OUT.read_bytes())
    assert reg["homes"] == home["homes"] and reg["manifest_sha256"] == PIN
    receipts = reg["input_sha256"]
    assert all(sha(DATA / name) == value for name, value in receipts.items())
    return {
        **{k: info[k] for k in ("release", "run", "seed")},
        "manifest_sha256": PIN,
        "group": home["group"],
        "homes": home["homes"],
        "source_sha256": {
            **receipts,
            member.name: sha(member),
            sky.OUT.name: sha(sky.OUT),
        },
    }


def curvature(d):
    if (
        d.shape != (6, 6)
        or not np.isfinite(d).all()
        or not np.array_equal(d, d.T)
        or np.any(np.diag(d))
    ):
        raise ValueError("need six symmetric signed chords with zero diagonal")
    margin = min(abs(np.linalg.eigvalsh(d)))
    if margin <= 5 * ERR:
        raise ValueError("six distinct independent lifts required at this resolution")
    v = np.linalg.solve(d, np.ones(6))
    dk = 2 * (v @ v) * 5 * ERR / (1 - 5 * ERR / margin)
    return 2 * v.sum(), dk, margin


def predict(g, base):
    """Return five-anchor forecasts for all pairs, including self comparisons."""
    b = g[np.ix_(base, base)]
    a = np.linalg.solve(b, g[base, :]).T
    return a @ g[base, :], a


def chart(p):
    """Normalize the anchor forecasts. Put 7 earlier on the geodesic to 0."""
    if np.any(np.diag(p) <= 0):
        raise ValueError("nonspacelike embedding vector")
    l = p / np.sqrt(np.outer(p.diagonal(), p.diagonal()))
    q = l[0, 7]
    if q <= 1:
        raise ValueError("timelike origin pair needed")
    scale = l[:, 0] - (q * l[:, 0] - l[:, 7]) / np.sqrt(q * q - 1)
    if np.min(scale) <= 0:
        raise ValueError("outside chosen flat chart")
    m = 1 / scale
    squares = (m[:, None] - m) ** 2 + 2 * (1 - l) * np.outer(m, m)
    return l, m, squares


def calibrate(d, record, ans):
    """Compare each independently anchored chart to the original delay setters."""
    g = 1 - ans["curvature"] * d / 2
    x = record[:, 4:8] / record[0, 4]
    truth = np.sum((x[:, None, 1:] - x[:, 1:]) ** 2, axis=2)
    results = []
    for frame in ans["frames"]:
        p, _ = predict(g, frame["anchors"])
        l, m, squares = chart(p)
        gram = (squares[:, 0, None] + squares[:, 0] - squares) / 2
        results.append(
            {
                "anchors": frame["anchors"],
                "projected_gram_error": abs(l - g).max(),
                "delay_ratios": m,
                "delay_ratio_error": abs(m - x[:, 0]).max(),
                "spatial_square_error": abs(squares - truth).max(),
                "spatial_gram_spectrum": np.linalg.eigvalsh(gram),
            }
        )
    return results


def infer(d):
    six = d[np.ix_(SIX, SIX)]
    k, dk, gap = curvature(six)
    if np.count_nonzero(np.linalg.eigvalsh(six) > 0) != 2:
        raise ValueError("need two positive and four negative chord directions")
    if not k > dk:
        raise ValueError("curvature sign unresolved or nonpositive")
    g = 1 - k * d / 2
    # Treat additive errors in all eight pair records. The diagonal is exact.
    eg = 7 * (dk * abs(d).max() + (k + dk) * ERR) / 2
    out = []
    for base in BASES:
        b = g[np.ix_(base, base)]
        eig = np.linalg.eigvalsh(b)
        least = min(abs(eig))
        if least <= eg or np.count_nonzero(eig < 0) != 1:
            raise ValueError("unresolved Lorentz frame")
        forecast, coef = predict(g, base)
        missing = sorted(set(range(8)) - set(base))
        # Schur complement perturbation in the original basis. Each residual
        # vector subtracts its projection on the five anchors.
        lengths = 1 + np.sum(coef[missing] ** 2, axis=1)
        bound = max(lengths) * eg / (1 - eg / least)
        out.append(
            {
                "anchors": base,
                "anchor_eigenvalues": eig,
                "largest_gram_residual": abs(g - forecast).max(),
                "gram_residual_uncertainty": bound,
                "held_chord_prediction": 2 * (1 - forecast[5, 6]) / k,
                "held_chord_observed": d[5, 6],
            }
        )
    closure = d[HOLD][:, SIX] @ np.linalg.solve(d[np.ix_(SIX, SIX)], np.ones(6)) - 1
    return {
        "curvature": k,
        "curvature_uncertainty": dk,
        "six_min_singular": gap,
        "closure_error": closure,
        "frames": out,
    }


def panel(f, response):
    rec = sky.recording(KEY, f, settings())
    w = np.zeros((8, 8), complex)
    for i, j in combinations(range(8), 2):
        value = sky.sky_read(rec[i], rec[j], response, n=N)
        w[i, j], w[j, i] = value, value.conjugate()
    i, j = np.triu_indices(8, 1)
    assert np.all(w[i, j].real < -0.25)
    d = np.zeros_like(w.real)
    d[i, j] = d[j, i] = 1 / w[i, j].real
    ans = infer(d)
    # Replace both gates by the constant one. Leave all stop settings intact.
    bare = d * np.outer(2 * rec[:, 8], 2 * rec[:, 8])
    # A position-dependent gain preserves all directional delays.
    weight = 1 + 10 * np.sum(rec[:, 5:8] ** 2, axis=1)
    varied = infer(d / np.outer(weight, weight))
    wrong = sky.sky_read(rec[5], rec[6], response, n=N, reverse=True)
    return {
        "input_words_and_calibration": rec,
        "real_upper_triangle": w[i, j].real,
        "imaginary_max": abs(w.imag).max(),
        "readout": ans,
        "chart_checks": calibrate(d, rec, ans),
        "unity_trigger_curvature": curvature(bare[np.ix_(SIX, SIX)])[0],
        "changed_gain": varied,
        "mismatched_bearing_chord": 1 / wrong.real,
    }


def make():
    header = source()
    guide = sky.guide
    tapes = guide.tapes(guide.HORIZON)
    pilot = json.loads(guide.OUT.read_bytes())
    assert np.max(abs(tapes[pilot["sampled_sweeps"]] - pilot["sign_plus_X_Y"])) < 1e-12
    path = guide.ordered(tapes)
    return {
        **header,
        "six": SIX,
        "sweeps_per_delay": N,
        "chord_error_budget": ERR,
        "panels": {str(f): panel(f, path) for f in (0, -1)},
    }


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12)
    return x


if __name__ == "__main__":
    print(json.dumps(clean(make()), indent=1))
