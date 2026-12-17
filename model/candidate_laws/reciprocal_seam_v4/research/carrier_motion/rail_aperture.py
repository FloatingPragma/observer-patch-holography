"""Recover every changing electric reading of the 27-circuit cut from 27 numbers."""

import argparse
import json
import subprocess
from fractions import Fraction as Q

import numpy as np
import sympy as sy

from .registration import HERE, MOUNT, RELEASE, digest

SOURCE = HERE.parents[2] / "reciprocal_seam/particles/observer_census"
FILES = [
    "field/readings.json",
    "free_modes/modes.json",
    "free_modes/rest_term/readings.json",
    "free_modes/changed.json",
]
RUN = "level202-r3000"
ID = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
# Column pivots of the transposed, unscaled response over visits 1..1500.
# Selection uses only calibration. Certification uses integer arithmetic.
DATES = {
    "near": [
        2,
        740,
        149,
        891,
        133,
        721,
        606,
        1459,
        1413,
        978,
        374,
        1282,
        1318,
        1189,
        239,
        1493,
        906,
        840,
        1325,
        765,
        685,
        551,
        1000,
        264,
        499,
    ],
    "far": [
        2,
        471,
        586,
        418,
        971,
        89,
        871,
        993,
        403,
        287,
        1101,
        1246,
        309,
        756,
        765,
        520,
        831,
        137,
        1379,
        1332,
        1429,
        153,
        1356,
        40,
        887,
    ],
}
SCALE = 10**12


def setup():
    records = [json.loads((SOURCE / f).read_bytes()) for f in FILES]
    field, modes, panel, changed = records
    for v in records:
        assert (v["release"], v["run"], v["manifest_sha256"]) == (RELEASE, RUN, ID)
    assert field["trace_sha256"] == panel["trace_sha256"] == modes["trace_sha256"]
    edges = [s["owners"] for s in field["seams"]]
    faces = panel["panel"]["circuit_offsets"]
    taps = {k: edges.index(v) for k, v in modes["listeners"].items()}
    assert taps == {"near": 51, "far": 1, "isolated": 13, "connected": 32}
    opening = np.array([s["opening"] for s in field["seams"]], dtype=object)
    shots = {}
    for name, row in changed["trials"].items():
        e = opening.copy()
        for i in row["seam_additions"]:
            e[i] -= 3
        shots[name] = e
    pilots = np.zeros((len(edges), len(faces)), dtype=object)
    for j, ring in enumerate(faces):
        for a, b in zip(ring, ring[1:] + ring[:1], strict=True):
            pilots[edges.index(sorted([a, b])), j] = 1 if a < b else -1
    return modes, edges, faces, taps, shots, pilots


def calibrate(first, second, pivots):
    """Paired electric increments of pilots only. No faces or initial fields."""
    a, b = map(sy.Matrix, (first, second))
    t = a[pivots, :].inv(method="DM") * b[pivots, :]
    if a * t != b:
        raise ValueError("incompatible returns outside calibration panel")
    g = 18 * sy.eye(t.rows) - t
    loop = -a * g.inv(method="DM")
    if loop.T * loop != g or not all(v.is_Integer for v in loop):
        raise ValueError("failed reciprocity")
    return np.array(t.tolist(), dtype=object).astype(int).astype(object), np.array(
        loop.tolist(), dtype=object
    ).astype(int).astype(object)


def rows(first, t, steps):
    """Scaled response rows at visits n = 1, 2, ... ."""
    prev = np.zeros_like(first)
    cur = first
    for _ in range(steps):
        yield cur
        prev, cur = cur, cur @ t - 81 * prev


def inf_norm(a):
    return max(sum(abs(x) for x in row) for row in a)


def certify(first, t, tap, dates, extra, g):
    """Approximate left inverse certified against the exact unscaled rows."""
    requested = {v for v in dates}
    table = {
        n: r[0]
        for n, r in enumerate(rows(first[[tap]], t, max(dates)), 1)
        if n in requested
    }
    chosen = [(table[n], n) for n in dates] + [(first[i], 1) for i in extra]
    a = np.array(
        [[round(Q(int(u) * SCALE, 9**n)) for u in r] for r, n in chosen], dtype=object
    )
    candidate = sy.Matrix(a).inv(method="DM") * SCALE**2
    z = np.array(
        [[round(Q(int(x.p), int(x.q))) for x in row] for row in candidate.tolist()],
        dtype=object,
    )
    zn = Q(inf_norm(z), SCALE)
    err = Q(
        inf_norm(np.eye(len(a), dtype=object) * SCALE**2 - z @ a), SCALE**2
    ) + zn * len(a) / (2 * SCALE)
    if err >= 1:
        raise ValueError("unresolved inverse")
    bound = zn / (1 - err)
    limit = Q(1, 2) / (inf_norm(g) * bound)

    # Outward rounding keeps the published bounds invariant across platforms.
    def ceiling(x):
        return -(-x.numerator // x.denominator)

    return {
        "visits": sorted(dates),
        "residual_upper_billionths": ceiling(err * 10**9),
        "inverse_norm_upper": ceiling(bound),
        "integer_curl_abs_noise_strict_millionths": int(limit * 10**6),
    }


def independent(edges, faces, shots, steps):
    request = {
        "collider": str(HERE.parents[5] / "large-defect-collider"),
        "edges": edges,
        "faces": faces,
        "opening": [0] * len(edges),
        "tests": {k: v.tolist() for k, v in shots.items()},
        "steps": steps,
    }
    data = json.loads(
        subprocess.check_output(
            ["node", str(SOURCE / "field/replay.mjs")],
            input=json.dumps(request).encode(),
        )
    )
    out = {}
    for k, v in data["readings"].items():
        numbers = np.array([list(map(int, row)) for row in v], dtype=object)
        out[k] = numbers[1:] - 9 * numbers[:-1]
    return out


def archive(modes, first, t, taps, x):
    """Check every pair of signed increments. The first 25 are the inverse inputs."""
    root = MOUNT / RELEASE / "observations" / RUN
    trace = root / "face-field/ticks.ndjson"
    assert (
        digest(root / "manifest.json") == ID and digest(trace) == modes["trace_sha256"]
    )
    idx = [taps[k] for k in DATES]
    denom = int(sy.ilcm(*(r.q for r in x)))
    num = np.array([int(r * denom) for r in x], dtype=object)
    forecast = rows(first[idx], t, 3000)
    prev = None
    with trace.open() as stream:
        for n, line in enumerate(stream):
            v = json.loads(line)
            assert v["tick"] == n
            pair = np.array(
                [int(s, 16) for s in v["outward_numerators_hex"]], dtype=object
            )
            assert list(-pair) == [int(s, 16) for s in v["peer_numerators_hex"]]
            if prev is not None:
                assert np.array_equal(next(forecast) @ num, (pair - 9 * prev) * denom)
            prev = pair
    assert n == 3000


def make(verify=False):
    modes, edges, faces, taps, shots, p = setup()
    g = p.T @ p
    a = -p @ g
    b = a @ (18 * np.eye(len(g), dtype=object) - g)
    if verify:
        data = independent(
            edges,
            faces,
            {str(i): v for i, v in enumerate(p.T)} | {"blank": p[:, 0] * 0},
            2,
        )
        assert not data["blank"].any()
        check = np.stack([data[str(j)] for j in range(len(g))], axis=-1)
        assert np.array_equal(check, np.stack([a, b]))
        a, b = check
    t, loop = calibrate(a, b, modes["first_increment_panel"])
    assert np.array_equal(loop, p)
    g = 18 * np.eye(len(t), dtype=object) - t
    poly = sy.Matrix(g).charpoly()
    assert poly.is_sqf
    near, far = taps["near"], taps["far"]
    extra = [taps["isolated"], taps["connected"]]
    r = list(rows(a, t, 52))
    panels = [
        sy.Matrix(np.vstack([v[[near, far, *extra]] for v in r[:i]])).rref()[1]
        for i in (12, 13)
    ]
    stacked = sy.Matrix(np.vstack([v[[near, far]] for v in r[:27]]))
    hidden = stacked.nullspace()
    assert len(hidden) == 2
    for val in (6, 7):
        (unit,) = (sy.Matrix(g) - val * sy.eye(len(g))).nullspace()
        assert (stacked * unit).is_zero_matrix
    inverses = {}
    receipt = {}
    for name, dates in DATES.items():
        tap = taps[name]
        H = sy.Matrix([v[tap] for v in r[:25]] + [a[i] for i in extra])
        determinant = int(H.det(method="domain-ge"))
        assert determinant
        inverses[name] = H.inv(method="DM")
        receipt[name] = {
            "scaled_determinant": str(determinant),
            "delayed": certify(a, t, tap, dates, extra, g),
        }
    independent_data = independent(edges, faces, shots, 52) if verify else None
    results = {}
    for name, e in shots.items():
        # Offline replay from the opening. Independent mode feeds only the
        # Collider's public paired records to the two decoders.
        q = -loop.T @ e
        direct = np.stack([loop @ z[0] for z in rows(q[None, :], t.T, 52)])
        data = independent_data[name] if verify else direct
        assert np.array_equal(data, direct)
        solutions = {}
        for key, inv in inverses.items():
            obs = list(data[:25, taps[key]]) + list(data[0, extra])
            solutions[key] = inv * sy.Matrix(obs)
        x = solutions["near"]
        assert x == solutions["far"] and sy.Matrix(g) * x == -sy.Matrix(q)
        den = int(sy.ilcm(*(v.q for v in x)))
        num = np.array([int(v * den) for v in x], dtype=object)
        assert np.array_equal(np.stack([v @ num for v in r]), data * den)
        if verify and name == "reference":
            archive(modes, a, t, taps, x)
        results[name] = {
            "recovered_signed_circulations": list(-q),
            "extra_first_scaled": list(data[0, extra]),
            "predicted_nonzero_links": int(data.any(axis=0).sum()),
            "held_per_decoder": data.size - 27,
        }
    return {
        "source": {
            k: modes[k]
            for k in [
                "release",
                "run",
                "seed",
                "shot",
                "manifest_sha256",
                "trace_sha256",
                "listeners",
            ]
        },
        "inputs": {f: digest(SOURCE / f) for f in FILES},
        "scope": "2a. Free electric changes on one 193-link cut with zero initial magnetic field. Near and Far archived for the reference. Extra listeners, closed pilots and changed launches are follow-ups. Visits order the comparison, with no proper time assigned.",
        "calibration": {
            "circuits": len(g),
            "links": len(edges),
            "visits": 2,
            "max_circulation_row_sum": inf_norm(g),
            "simple_spectrum": bool(poly.is_sqf),
            "blind_eigenvalues": [6, 7],
            "joint_rank": stacked.cols - len(hidden),
            "four_tap_rank_at_12_and_13": list(map(len, panels)),
            "static_dimension_before_constraints": len(edges) - len(g),
        },
        "decoders": receipt,
        "records": results,
        "verification": "--verify-mount checks the 27 pilots, blank, four 52-visit runs through the Collider and both archived paths through visit 3000. Each receiver withholds 2975 of its own archived changes.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
