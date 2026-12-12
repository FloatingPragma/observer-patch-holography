"""Compile charge-preserving circuits and acquire timing and pulse readouts."""

from pathlib import Path
from hashlib import sha256
import json
import subprocess
from argparse import ArgumentParser

import networkx as nx
import numpy as np

from ....electric import swap_term

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
LDC = LAW.parents[3] / "large-defect-collider"
ARC = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000"
)
PIN = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
N = 24


def write(edges, faces, g, source, weights):
    left, right = edges[source]  # lower and upper after the sharp change
    labels = {x: x for x in g}
    currents = np.zeros((len(edges), len(g)), int)
    labels_ix = {v: i for i, v in enumerate(g)}
    calls = []

    def move(a, b):
        assert g.has_edge(a, b)
        a, b = sorted((a, b))
        edge = edges.index((a, b))
        calls.append(edge)
        currents[edge, labels_ix[labels[b]]] += 1
        currents[edge, labels_ix[labels[a]]] -= 1
        labels[a], labels[b] = labels[b], labels[a]

    def transpose(path):
        seq = list(zip(path, path[1:]))
        for a, b in seq + seq[-2::-1]:
            move(a, b)

    for face, s in weights:
        rim = faces[face][::s]
        # Conjugate by endpoint exchanges. Intermediate stocks return in place.
        pick = []
        for origin, target in zip((left, right), rim[:2]):
            loc = next(x for x in g if labels[x] == origin)
            path = nx.shortest_path(g, loc, target)
            pick.append(path)
            transpose(path)
        move(*rim[:2])
        transpose(rim[1:] + rim[:1])
        for path in reversed(pick):
            transpose(path)
    assert all(x == labels[x] for x in g)
    assert np.all(currents[:, labels_ix[left]] == -currents[:, labels_ix[right]])
    assert np.count_nonzero(currents) == 2 * np.count_nonzero(
        currents[:, labels_ix[right]]
    )
    # Physical controls for all ordered stock labels encountered by a swap.
    from ....electric import CHARGE_THIRDS

    for a, x in enumerate(CHARGE_THIRDS):
        for b, y in enumerate(CHARGE_THIRDS):
            q = swap_term(a, b)
            assert (q.flux, q.left, q.right) == (y - x, b, a)
    assert (CHARGE_THIRDS[5], CHARGE_THIRDS[4]) == (-3, 0)
    return calls, 3 * currents[:, labels_ix[right]]


def fringes(w, u, z, k, h):
    nu = np.sqrt(w * (1 - h * h * w / 4))
    x0 = 3 * u.T @ z
    x = x0.copy()
    p = np.zeros_like(x)
    readings = []
    for n in range(1, N + 1):
        p -= h * w * x
        x += h * p
        delta = x - x0
        d2 = nu * delta**2 + (p - h * w * delta / 2) ** 2 / nu
        readings.append(
            [round(np.exp(-t * d2.sum() / 72), 14) for t in [1, 1.25 + 0.25 * k]]
        )
    return readings


def acquire():
    manifest = (ARC / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == PIN
    chart = (ARC / "face-field/manifest.json").read_bytes()
    assert (
        sha256(chart).hexdigest()
        == json.loads(manifest)["files"]["level202-r3000/face-field/manifest.json"][
            "sha256"
        ]
    )
    m = json.loads(chart)
    changes = (LDC / "docs/LSS/data/observer-readings/changed.json").read_bytes()
    assert (
        sha256(changes).hexdigest()
        == "3765f0b0c17d09753f2b13cbe3e02f2de875a2a2f94cf2503c7546e3ced064cc"
    )
    receipt = json.loads(changes)
    assert receipt["manifest_sha256"] == PIN and receipt["charge_matched_shot"] == 829
    rows = m["chart_edges_and_initial_outward_thirds"]
    edges = [(int(a), int(b)) for a, b, _ in rows]
    opening = [v for _, _, v in rows]
    faces = [list(map(int, f)) for f in m["declared_faces_by_offset"]]
    C = np.zeros((len(edges), len(faces)), int)
    for j, f in enumerate(faces):
        for a, b in zip(f, f[1:] + f[:1]):
            C[edges.index(tuple(sorted((a, b)))), j] = 1 if a < b else -1
    g = nx.Graph(edges)
    X = C.T @ C
    w, u = np.linalg.eigh(X)
    h = 1 / 3
    assert min(w) > 0 and max(w) < 9
    tests = {"ref": np.zeros(len(edges), int)}
    cases = []
    for k, (src, listener, weights) in enumerate(
        [(14, 13, [(2, 1)]), (91, 32, [(3, 1), (5, -1), (8, -1), (13, 1)])]
    ):
        actual = receipt["contacts"][k]
        assert (
            actual["edge"] == src
            and actual["owners"] == list(edges[src])
            and actual["nonzero"] == -3
        )
        route, j = write(edges, faces, g, src, weights)
        z = np.zeros(27, int)
        for i, s in weights:
            z[i] = s
        assert np.array_equal(j, 3 * C @ z)
        assert np.array_equal(X @ z, (6 + k) * z)
        # Recombine with idle after n updates. Compare vacuum and injected noise.
        readings = fringes(w, u, z, k, h)
        pulse = np.zeros(len(edges), int)
        pulse[src] = -3
        tests[str(src)] = pulse
        cases.append(dict(source=src, listener=listener, route=route, fringes=readings))
    tests["joint"] = tests["14"] + tests["91"]
    tests["reverse"] = -tests["joint"]
    payload = dict(
        edges=edges,
        faces=faces,
        collider=str(LDC),
        opening=opening,
        steps=N,
        tests={k: x.tolist() for k, x in tests.items()},
    )
    kernel = LAW / "particles/observer_census/field/replay.mjs"
    replay = json.loads(
        subprocess.check_output(
            ["node", str(kernel)], input=json.dumps(payload).encode()
        )
    )
    for case in cases:
        case["signals"] = {
            name: [row[case["listener"]] for row in samples]
            for name, samples in replay["readings"].items()
        }
    return dict(
        manifest=PIN,
        chart=sha256(chart).hexdigest(),
        collider=replay["sha256"],
        edges=edges,
        faces=faces,
        cases=cases,
        path=nx.shortest_path(g, edges[13][0], edges[32][0]),
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--write", action="store_true")
    result = json.loads(json.dumps(acquire()))
    dest = HERE / "records.json"
    if p.parse_args().write:
        with dest.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    reference = json.loads(dest.read_bytes())
    for a, b in zip(reference["cases"], result["cases"], strict=True):
        np.testing.assert_allclose(
            a.pop("fringes"), b.pop("fringes"), rtol=0, atol=2e-13
        )
        print(len(a["route"]), a["source"])
    assert result == reference
    print(result["path"])
