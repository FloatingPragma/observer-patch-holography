"""Do the first terminal pair detections give the recovered distances?"""

import json

import numpy as np
from flint import acb_mat, ctx

from . import strand_clock, strand_motion
from .registration import HERE, digest

PLACES = ("AB", "BC", "CD", "AD")


def first():
    # Independent repetitions, no monitoring between the two endpoints.
    # Keep all twelve possible colour and weak orders at the starting pair.
    s, _, y, _ = strand_motion.apparatus()
    pos = np.array(strand_motion.JOINT)[y, 0]
    groups = [np.flatnonzero(pos == strand_motion.NAMES.index(t)) for t in PLACES]
    assert all(len(q) == 12 for q in groups)
    t = np.zeros((4, 4), int)
    margin = np.eye(4)
    reach = np.eye(120, dtype=bool)
    with ctx.workprec(160):
        U = strand_clock.enclose(s)
        P = acb_mat(np.eye(120, dtype=int).tolist())
        for k in (1, 2):
            P = U * P
            rows = P.tolist()
            for layer in s.layers:
                for edge in layer:
                    reach |= reach[s.swaps[edge]]
            for i, a in enumerate(groups):
                for j, b in enumerate(groups):
                    if i == j or t[i, j] or not reach[np.ix_(b, a)].any():
                        continue
                    A = acb_mat([[rows[l][m] for m in a] for l in b])
                    H = (A.transpose().conjugate() * A).tolist()
                    low = [
                        row[l].real - sum(abs(v) for m, v in enumerate(row) if l != m)
                        for l, row in enumerate(H)
                    ]
                    assert all(z > 0 for z in low)
                    margin[i, j] = min(
                        np.nextafter(float(z.lower()), -np.inf) for z in low
                    )
                    t[i, j] = k
    assert np.all((t > 0) | np.eye(4, dtype=bool))
    return t, margin


def arrivals():
    sector, _, labels, z = strand_motion.apparatus()
    U = strand_motion.unitary(sector)
    ids = np.array(strand_motion.JOINT)[labels, 0]
    rng = np.random.default_rng(202612161446)
    N = 2**16
    table = []
    for home in PLACES:
        j = strand_motion.NAMES.index(home)
        a = z[:, None] if home == "BC" else np.eye(len(z))[:, ids == j] / np.sqrt(12)
        trial = []
        for _ in range(2):
            a = U @ a
            law = np.bincount(ids, np.sum(abs(a) ** 2, axis=1), minlength=10)
            trial.append(rng.multinomial(N, law).tolist())
        table.append(trial)
    counts = np.array(table)
    hits = counts[:, :, [strand_motion.NAMES.index(t) for t in PLACES]]
    assert np.all(hits.sum(axis=1) > 0)
    observed = (np.argmax(hits > 0, axis=1) + 1) * (1 - np.eye(4, dtype=int))
    return observed, {"N": N, "target_order": strand_motion.NAMES, "counts": table}


def make():
    before = HERE / "native_echo.json"
    r = json.loads(before.read_bytes())
    t, m = first()
    sampled, data = arrivals()
    np.testing.assert_array_equal(sampled, t)
    q = r["histories"]["unselected"]["agreement"]["common_intervals"]
    times = np.asarray(q)
    # Correct for both endpoint delays. The self-read is at release.
    L = times[t] + times[t.T]
    up = L[0, 2, 1]
    lo = L[0, 1, 0] + L[1, 2, 0]
    assert lo > up
    ratio = L[1, 3] / L[1, 2, ::-1]
    checks = {}
    for h, record in r["trials"]["birth"]["readings"].items():
        ix = [strand_motion.NAMES.index(t) for t in PLACES]
        x = np.array(record["calibrated"]["positions"])[ix]
        d = np.linalg.norm(x[:, None] - x[None, :], axis=-1)
        assert abs(d[0, 1] + d[1, 2] - d[0, 2]) < 1e-12
        depth = float(d[1, 3] / d[1, 2])
        assert depth > ratio[1]
        checks[h] = {"distance": d.tolist(), "depth_to_transverse": depth}
    return {
        "source": r["source"],
        "inputs": {p.name: digest(p) for p in [before, HERE / "strand_clock.json"]},
        "scope": "2a to 2b. First positive W detection at complete returns on fresh copies. Starts other than BC are supplied settings in the same sector. Use the matched phase clock on replicas, independent of the start. No interpolation inside a return.",
        "order": list(PLACES),
        "first_returns": t.tolist(),
        "fresh_counts": data,
        "probability_lower": m.tolist(),
        "clock": times[:3].tolist(),
        "sums": L.tolist(),
        "direct_upper": float(up),
        "via_lower": float(lo),
        "per_reading_slack_lower": float((lo - up) / 8),
        "depth_ratio_if_flight": ratio.tolist(),
        "paired_ruler": checks,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
