"""Independent link kick, using the Collider chart. Check the withheld C to D comparison."""

import json
import sys
from pathlib import Path

import numpy as np

from .local_pairs import HERE, mix, recover, stops
from .merged_chart import load


def propagate(incidence, areas, sources, targets, count):
    _, edges, sign = sources
    _, to, flip = targets
    if len(edges) != 3 or len(to) != 3:
        raise ValueError("Need all three enrolled seams")
    curl = incidence.tocsr()
    adj = curl.T.tocsr()
    steps = 1 / (3 * areas)
    out = np.empty((count, 2, 2))
    for j in range(2):
        fields = np.zeros(len(areas))
        phase = np.zeros(curl.shape[0])
        phase[edges[j]] = sign[j]
        for n in range(count):
            out[n, j] = flip[:2] * phase[to[:2]]
            fields -= (adj @ phase) * steps
            phase += (curl @ fields) / 3
    return out


def verify(collider):
    sys.path.insert(0, str(collider / "science/sphere_light"))
    from chart import build

    data = json.loads((HERE / "local_pair_phases.json").read_bytes())
    p, r, on, ref, journal = load(8)
    ext = build(
        {
            "owners": len(p),
            "peers": p.astype(np.int64),
            "back": r.astype(np.int64),
            "enrolled": on,
            "level": 8,
            "seed": ref["seed"],
        }
    )
    if not np.array_equal(ext.hops, journal) or any(
        data["chart"][k] != v for k, v in ref.items()
    ):
        raise ValueError("Archive mismatch")
    stations = data["stations"]
    phases = data["increments"]
    source, target = [ext.outward(stations[k]["owner"]) for k in "CD"]
    held = np.array(phases["CD"]).reshape(-1, 2, 2)
    check = propagate(ext.C, ext.area(), source, target, len(held))
    delta = float(abs(check - held).max())
    measured = recover(check.reshape(len(held), 4))
    estimated, c, d = (recover(phases[k]) for k in ("CD", "C", "D"))
    result = {}
    for r in (2, 4, 6, 8, 12, 16, 24):
        if 64 * r > len(estimated):
            continue
        result[r] = float(
            max(
                abs(mix(c, d, measured, r, n) - mix(c, d, estimated, r, n)).max()
                for n in stops(r)
            )
        )
    if delta > 1e-8 or max(result.values()) > 1e-5:
        raise ArithmeticError("Unresolved validation")
    return {
        "source": stations["C"]["owner"],
        "target": stations["D"]["owner"],
        "increments_per_pair": len(held),
        "max_phase_error": delta,
        "max_after_filtering": result,
        "archive": ref,
    }


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), indent=2))
