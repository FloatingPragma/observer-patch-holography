"""Compare the independent Collider chart and first-order field with the phase response."""

import json
import sys
from pathlib import Path

import numpy as np

from .merged_chart import block, geometry, load
from .merged_sky import gains, taps
from .merged_source import instruments

HERE = Path(__file__).parent


def relay(peers, on, chart):
    seen = np.zeros(len(peers), bool)
    for ids in (chart.seam_a, chart.seam_b):
        seen[ids[~chart.bridge]] = True
    count = int((chart.member & ~seen).sum())
    depth = 0
    while (chart.member & ~seen).any():
        nxt = seen | np.any(on & seen[peers], axis=1)
        if np.array_equal(nxt, seen):
            raise ValueError("Disconnected reader")
        seen = nxt
        depth += 1
    return count, depth


def staggered(k, ap, r, row):
    """Half kick from zero centred momentum, then drift and kick."""
    g = gains()
    q = ap.T @ g
    p = -(k @ q) / 6
    kt = k.T.tocsr()
    limits = np.repeat(abs(taps(r)), 2)
    terms = np.zeros((len(limits), 3))
    error = 0.0
    for n, ref in enumerate(row["training"]):
        if n:
            q += (kt @ p) / 3
            p -= (k @ q) / 3
        response = ap @ q
        tr = np.diag(g[:, :2].T @ response[:, :2])
        error = max(error, float(np.max(abs(tr - ref))))
        ii = limits == n
        terms[ii] = g[ii, 2:] * response[ii, 2:]
    for key in ("electric", "reversed_direction"):
        if key == "reversed_direction":
            terms[:20] *= -1
        error = max(error, float(np.max(abs(terms.sum(axis=0) - row["held"][key]))))
    if error > 1e-10:
        raise ArithmeticError(error)
    return error


def verify(collider):
    sys.path.insert(0, str(collider / "science/sphere_light"))
    from chart import build

    data = json.loads((HERE / "merged_counts.json").read_text())
    results = []
    for level in (1, 2, 3, 4, 8):
        p, r, on, ref, journal = load(level)
        own = geometry(p, r, on)
        other = build(
            {
                "owners": len(p),
                "peers": p.astype(np.int64),
                "back": r.astype(np.int64),
                "enrolled": on,
                "level": level,
                "seed": ref["seed"],
            }
        )
        if not np.array_equal(other.hops, journal):
            raise ValueError("Different origins")
        index = np.empty(len(own.area), dtype=np.int64)
        labels = own.cell[own.points.ravel()]
        index[labels] = other.face
        if not (
            np.array_equal(index[labels], other.face)
            and len(np.unique(index)) == other.F
            and np.array_equal(other.area6[index], np.rint(6 * own.area))
        ):
            raise ValueError("Different merged cells")
        pair = relay(p, on, other)
        summary = own.summary
        if pair != (summary["no_local_radiation"], summary["max_relay"]):
            raise ValueError("Different relay")
        k = other.C[:, index].multiply(1 / np.sqrt(own.area)).tocsr()
        delta = k.T @ k - own.matrix
        if delta.nnz and np.max(abs(delta.data)) > 1e-12:
            raise ValueError("Different operator")
        row = {"level": level, "no_local_radiation": pair[0], "max_relay": pair[1]}
        if level == 8:
            if summary | ref != data["chart"]:
                raise ValueError("Different archive")
            disks = [block(own, level, i) for i in range(20)]
            row["staggered_error"] = [
                staggered(
                    k, instruments(own, disks, trial["radius"]), trial["radius"], trial
                )
                for trial in data["runs"]
            ]
        results.append(row)
    return results


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), indent=2))
