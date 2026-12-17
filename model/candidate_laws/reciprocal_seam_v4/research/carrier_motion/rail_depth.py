"""Reserved depth comparison from the occupied one-return P and Q reports."""

import argparse
import itertools
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .registration import HERE, digest

ROOT = HERE.parents[5] / "output" / "identity-wave-20261216"
NAMES = "GABCDEHJKLF"
INITIAL = "02323111110"
Q = np.array([0, 1, 0, -3])
DEN = 1_000_000
GRID = np.array([18, 162, 1458])
SORT = {"P": [3], "Q": [2, 3]}
CAL = {
    "BC": "02233111110",
    "CD": "02332111110",
    "DE": "02321311110",
    "EH": "02321131110",
    "DL": "02321111130",
}


def flight(rail, parked=False):
    # Exhaust the visible choices, using no transition probabilities.
    edges = sorted(rail["edges"], key=lambda a: a[-1])
    assert ["".join(NAMES[j] for j in edge[:2]) for edge in edges] == [
        "AJ",
        "DL",
        "GA",
        "BC",
        "BK",
        "AB",
        "CD",
        "DE",
        "EH",
        "EF",
    ]
    stages = [(0, 1, 3), (2, 4, 6), (5, 7), (8,), (9,)]
    w = {INITIAL: []}
    for layer in stages:
        for e in layer:
            if parked and e == 0:
                continue
            i, j = edges[e][:2]
            for key, path in list(w.items()):
                if key[i] == key[j]:
                    continue
                nxt = list(key)
                nxt[i], nxt[j] = nxt[j], nxt[i]
                word = "".join(nxt)
                assert word not in w
                w[word] = path + [NAMES[i] + NAMES[j]]
    return w


def decoder(words, unit, cols):
    raw = np.array([[int(d) for d in k] for k in words])
    v = Q[raw]
    loc = np.where(v == 0)[1].reshape(-1, 4)
    zero = (raw[np.arange(len(raw))[:, None], loc[:, :3]] == 2) @ [1, 2, 4]
    readings = np.rint(((v - v[0]) @ np.array(cols)) / unit * DEN).astype(int)
    unique = np.unique(readings, axis=0)
    assert len(unique) == len(np.unique(v, axis=0))
    d = np.abs(unique[:, None] - unique[None, :]).max(axis=2)
    keys = {(*s, z): w for s, z, w in zip(readings, zero, words, strict=True)}
    assert len(keys) == len(words)
    return keys, int(d[d > 0].min())


def held(words):
    # Two negative arrivals. The preceding E outcome differs by the final EF gate alone.
    pairs = {k: k[:5] + "3" + k[6:10] + "0" for k in words if k.endswith("33")}
    assert len(pairs) == 14
    for k, b in pairs.items():
        assert words[k] == words[b] + ["EF"]
        assert [e for e in words[k] if e in ("DL", "BC", "CD", "DE", "EH", "EF")] == [
            "DL",
            "BC",
            "CD",
            "DE",
            "EF",
        ]
    return pairs


def extract(root, rail, words):
    src = root / "settled.json"
    start = json.loads(src.read_text())
    assert (
        start["guide"] == rail["guide"] and start["manifest"] == rail["manifest_sha256"]
    )
    assert "".join("011123"[t] for t in start["types"]) == INITIAL
    table = root / "settled-active.json"
    a = json.loads(table.read_text())
    assert a["selected"]["links"] == ["GA", "BC"] and a["selected"]["after"] == 1
    evidence = {"sha256": {p.name: digest(p) for p in [src, table]}, "unit": a["unit"]}
    targets = held(words)
    wanted = sorted({INITIAL, *CAL.values(), *targets, *targets.values()})
    for h in "PQ":
        cols = np.array(a["selected"]["matrix"][h])[:, SORT[h]].tolist()
        code, _ = decoder(words, a["unit"], cols)
        reports = {}
        counts = {}
        stay = {}
        for bias, tags in itertools.product([0, 1], ["11111", "12312"]):
            p = root / f"free-{bias}-{tags}-1-{h}.npy"
            evidence["sha256"][p.name] = digest(p)
            rows = np.load(p, allow_pickle=False)
            assert len(rows) == len(words) and rows[:, -1].sum() == 2**28
            full = {code[(*r[SORT[h]], r[4])]: r for r in rows}
            assert set(full) == set(words)
            small = {k: full[k][:5].tolist() for k in wanted}
            assert not reports or reports == small
            reports = small
            stay[f"{bias}-{tags}"] = sum(
                int(r[-1]) for word, r in full.items() if word[7] == "1"
            )
            counts[f"{bias}-{tags}"] = [int(full[k][-1]) for k in wanted]
        evidence[h] = {
            "sort_columns": cols,
            "reports": reports,
            "counts": counts,
            "J_stay": stay,
        }
    return evidence


def decode(panel, h, unit, words):
    keys, gap = decoder(words, unit, panel["sort_columns"])
    reports = panel["reports"]
    for w, r in reports.items():
        assert keys[(*(r[i] for i in SORT[h]), r[4])] == w
    # Each signed reading comes from the measured integer lattice. Round
    # before differences so the propagated comparisons are exact.
    raw = np.array([v[:3] for v in reports.values()])
    z = np.rint(raw * GRID / DEN).astype(int)
    if np.any(abs(z * DEN - raw * GRID) * 2 > GRID):
        raise ValueError("outside transfer lattice")
    Y = dict(zip(reports, z, strict=True))

    def pulse(a, b, k):
        diff = Y[a] - Y[b]
        if np.any(diff % k):
            raise ValueError("incompatible contrast")
        return diff // k

    b = pulse(CAL["BC"], INITIAL, 3)
    u = pulse(CAL["CD"], INITIAL, 3)
    v = pulse(CAL["DE"], INITIAL, -4)
    w = pulse(CAL["EH"], CAL["DE"], -4)
    # For the response b=B-C the BC booking gives b'_j=b_j-2*b_(j-1).
    # The measured C-D exchange then supplies u'_j=u_j-b_(j-1), u=D-C.
    for k in (1, 2):
        b[k] += 18 * b[k - 1]
        u[k] += 9 * b[k - 1]
    i = 1 if h == "P" else 0
    j = i + 1
    if u[i] == w[i] or (u[j] - w[j]) % (9 * (u[i] - w[i])):
        raise ValueError("bad temporal filter")
    factor = (u[j] - w[j]) // (9 * (u[i] - w[i]))

    def contrast(r):
        return int(r[j] - 9 * factor * r[i])

    U, V, W = map(contrast, (u, v, w))
    sigma = W - V
    assert U == W and sigma
    ell = contrast(pulse(CAL["DL"], INITIAL, -4))
    assert ell == sigma
    pairs = held(words)
    check = [contrast(pulse(a, c, -3)) for a, c in pairs.items()]
    assert check == [-sigma] * 14
    summary = {}
    for setting, z in panel["counts"].items():
        hits = dict(zip(reports, z, strict=True))
        assert min(z) > 0
        summary[setting] = {
            "both_negative_at_LF": sum(hits[k] for k in pairs),
            "J_positive": panel["J_stay"][setting],
            "both_and_J_positive": sum(hits[k] for k in pairs if k[7] == "1"),
            "min_count": min(z),
        }
    assert contrast(b) + V == -sigma
    return {
        "sorting_gap_millionths": gap,
        "writes": [i + 1, j + 1],
        "subtraction": int(factor),
        "denominator": int(GRID[j]),
        "CD_DE_EH": [U, V, W],
        "sigma": sigma,
        "DL": ell,
        "held_EF": check,
        "outward_gap": float(abs(sigma) * (3 - sqrt(5)) / (2 * GRID[j])),
        "core_extension_B_residual": contrast(b) + V,
        "samples": summary,
    }


def forecast(g, readings):
    # Fit to measured C,D,E,L. Compare F-E, separately bounding position errors.
    x = np.array(g["x"])
    rho = g["radius"]
    M = x[[3, 5, 9]] - x[4]
    y = x[10] - x[5]
    u, v, _ = readings["CD_DE_EH"]
    effects = np.array([-u, v, readings["DL"]])
    gradient = np.linalg.solve(M, effects)
    w = y @ np.linalg.inv(M)
    s = np.linalg.svd(M, compute_uv=False)[-1]
    ratio = 2 * sqrt(3) * rho / s
    assert ratio < 1
    err = 2 * rho * (1 + abs(w).sum()) * np.linalg.norm(gradient) / (1 - ratio) + 1.0e-9
    value = y @ gradient
    distance = np.linalg.norm(x[9] - x[10])
    return {
        "held_EF_center": round(float(value), 7),
        "error_upper": round(float(err) + 1e-6, 7),
        "LF_distance": [
            round(float(distance - 2 * rho) - 1e-6, 7),
            round(float(distance + 2 * rho) + 1e-6, 7),
        ],
    }


def make(root=None):
    path = HERE / "rail_signals.json"
    rail = json.loads(path.read_text())
    words = flight(rail)
    parked = flight(rail, True)
    assert parked == {w: path for w, path in words.items() if w[7] == "1"}
    assert set(CAL.values()) <= set(parked)
    proof = (
        extract(root, rail, words)
        if root
        else json.loads((HERE / "rail_depth.json").read_text())["evidence"]
    )
    readings = {h: decode(proof[h], h, proof["unit"], words) for h in "PQ"}
    modes = HERE / "rail_modes.json"
    survey = json.loads(modes.read_text())
    return {
        "source": {k: rail[k] for k in ["release", "run", "seed", "manifest_sha256"]},
        "rail_signals_sha256": digest(path),
        "rail_modes_sha256": digest(modes),
        "angular_comparison": {
            kind: {h: forecast(panels[h]["geometry"], readings[h]) for h in "PQ"}
            for kind, panels in survey["panels"].items()
        },
        "scope": "2a to 2b. One occupied return. A local affine electrical comparison on CDEHLF. Proper distance and propagation remain uncalibrated.",
        "words": len(words),
        "parked_J_words": len(parked),
        "parked_J_pairs": sum(k in parked for k in held(words)),
        "held": held(words),
        "comparisons": readings,
        "evidence": proof,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, nargs="?", const=ROOT)
    print(json.dumps(make(parser.parse_args().source), indent=2, allow_nan=False))
