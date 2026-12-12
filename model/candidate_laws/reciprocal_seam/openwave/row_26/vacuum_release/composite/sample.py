"""Neutral seven-word probes on the all-enrolled L4 chart."""

from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse.linalg import splu

from ..band_drift.measure import clean
from ..sphere import SEED, Survey, Vacuum

HERE = Path(__file__).resolve().parent


def spoke(g, center):
    return [
        (a, int(b))
        for a in sorted(map(int, g[center]))
        for b in sorted(g[a])
        if b != center
    ]


def calibration():
    raw = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    info = json.loads(raw)
    assert info["release"] == "20261203-electric-seams-v1"
    entry = next(z for z in info["runs"] if z["level"] == 4 and z["seed"] == SEED)
    s = Survey(4)
    v = Vacuum(s.full)
    radius = nx.single_source_shortest_path_length(v.graph, 0)
    # Transverse projection C(CᵀC)⁺Cᵀ grounded at face 0. A different
    # linear solve from c5, with no frequency or face-area factors.
    c = v.c[:, 1:].astype(float)
    solve = splu((c.T @ c).tocsc()).solve
    samples = {}
    for f in (0, 9, 43, 21):
        centers = (
            [0] if not f else sorted(int(j) for j, ring in s.faces.items() if f in ring)
        )
        data = []
        for j in centers:
            edges = spoke(s.g, j)
            assert len({x for edge in edges for x in edge}) == 9
            ids = [s.full.index[tuple(sorted(edge))] for edge in edges]
            kicks = np.array([v.kick(*edge) for edge in edges])
            # The two consecutive edges share one tip.
            single = np.sum(kicks**2, axis=1)
            corner = np.sum((kicks[::2] - kicks[1::2]) ** 2, axis=1)
            P = c[ids].toarray()
            resistance = 1 - np.diag(P @ solve(P.T))
            assert np.all((resistance > 0) & (resistance < 1))
            data.append(
                dict(
                    owner=j,
                    hops=radius[j],
                    single=single.tolist(),
                    corner=corner.tolist(),
                    resistance=resistance.tolist(),
                )
            )
        samples[str(f)] = data
    return dict(
        manifest_sha256=sha256(raw).hexdigest(),
        archive_sha256=entry["archive_sha256"],
        release=info["release"],
        seed=SEED,
        level=4,
        samples=samples,
    )


def geometry(s, j, pos):
    owners = [j, *s.g[j], *(b for _, b in spoke(s.g, j))]
    for a in owners:
        assert np.allclose(np.mean(pos[s.g[a]], axis=0), pos[a])
    return np.array([pos[b] - pos[a] for a, b in spoke(s.g, j)])


if __name__ == "__main__":
    print(json.dumps(clean(calibration()), indent=2))
