"""Recover oriented face phases from signed return probabilities on one cell."""

import argparse
from collections import Counter
from copy import deepcopy
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_01.order_stabilizer import (
    measure as prior,
)
from model.executable_model.carrier import CELL_SEAMS

HERE = Path(__file__).resolve().parent
RUN_HASH = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
INPUT_HASH = "c48a6d91b9e60388ba96a66747ce2430d3209ddb800e5430f01ea1f47da0e7d8"


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def inputs(manifest=None):
    raw = (prior.HERE / "readings.json").read_bytes()
    check(sha256(raw).hexdigest() == INPUT_HASH, "signed returns")
    receipt = json.loads(raw)
    release = (prior.LAW / "runs/manifest.json").read_bytes()
    check(sha256(release).hexdigest() == receipt["manifest_sha256"], "release pin")
    source = receipt["source"]
    check(
        source["release"]
        == json.loads(release)["release"]
        == "20261203-electric-seams-v1",
        "release",
    )
    check(source["run"] == "level202-r3000", "aperture")
    if manifest:
        check(sha256(Path(manifest).read_bytes()).hexdigest() == RUN_HASH, "run pin")
    return receipt


def recover(probabilities):
    """M_pq = <x | Q_p Q_q | x>. Each port's negative setting is listed first."""
    r = np.asarray(probabilities)
    check(r.shape == (24, 24) and np.all((0 <= r) & (r <= 1)), "probability panel")
    imag = (r[1::2, ::2] - r[::2, 1::2]) / (1 - np.sqrt(3) / 2)
    m = prior.gram(r) + 1j * imag
    check(np.allclose(m, m.conj().T, atol=1e-9, rtol=0), "reverse order")
    d = m.diagonal().real
    check(min(d) > 0, "missing reference overlap")
    return m, np.abs(m) ** 2 / np.outer(d, d)


def boundary(t):
    i, j, k = t
    return ((i, j), (j, k), (k, i))


def orient(edges, seed):
    """Use one declared orientation per surface, propagate opposite shared sides."""
    pending = {
        t for t in combinations(range(12), 3) if set(combinations(t, 2)) <= edges
    }
    check(len(edges) == 30 and len(pending) == 20, "surface size")
    pending.remove(tuple(sorted(seed)))
    faces = [seed]
    for t in faces:
        for i, j in boundary(t):
            for tri in sorted(pending):
                if i in tri and j in tri:
                    (k,) = set(tri) - {i, j}
                    faces.append((j, i, k))
                    pending.remove(tri)
    counts = Counter(side for t in faces for side in boundary(t))
    check(
        not pending and all(counts[i, j] == counts[j, i] == 1 for i, j in edges),
        "closure",
    )
    return faces


def surfaces(overlap):
    near = {(i, j) for i, j in combinations(range(12), 2) if overlap[i, j] > 0.5}
    cell = set(CELL_SEAMS)
    adj = [{b if a == i else a for a, b in cell if i in (a, b)} for i in range(12)]
    distance_two = {
        (i, j)
        for i, j in combinations(range(12), 2)
        if j not in adj[i] and adj[i] & adj[j]
    }
    check(near == distance_two, "weak neighbourhood")
    return {"native": orient(cell, (0, 5, 1)), "weak": orient(near, (0, 2, 8))}


def triples(m, faces):
    return np.array(
        [
            m[i, j] * m[j, k] * m[k, i] / (m[i, i] * m[j, j] * m[k, k])
            for i, j, k in faces
        ]
    )


def compare(receipt):
    projectors, gates, words = prior.pulses()
    projectors = -projectors
    source = receipt["source"]
    groups, fw, bw = prior.branches(source)
    port = source["gates"][1]["ports"][0]
    controls = {}
    for name, delta in (
        ("registered", (0, 3)),
        ("quarters", (0.75, 2.25)),
        ("halves", (1.5, 1.5)),
    ):
        altered = deepcopy(source)
        for t in altered["trials"]:
            shift = delta[t["birth"]["left"] - 4]
            t["birth"]["changeThirds"] = 3 - shift
            t["away"]["changeThirds"] = shift
            t["back"]["changeThirds"] = -shift
        g, f, b = prior.branches(altered)
        check(sum(f) == 3 and g == groups, "changed preparation")
        changed, copied = 0, set()
        for initial in (prior.I2, gates[2 * port + 1]):
            for h in (4, 5):
                reference = prior.read(groups[h], words, fw, bw, initial=initial)
                test = prior.read(g[h], words, f, b, initial=initial)
                changed += int(np.count_nonzero(test != reference))
                marked = prior.read(g[h], words, f, b, initial=initial, marker=True)
                copied.update(np.round(marked, 11).ravel().tolist())
        check(changed == 0 and copied == {0.5}, "material control")
        link = [float(prior.read(g[h], prior.I2, f, b, phase=1)) for h in (4, 5)]
        prior.close(link, (1 + np.cos(f[::-1])) / 2)
        controls[name] = {
            "outward": delta,
            "changed_material_entries": changed,
            "copied_arm_return": copied.pop(),
            "link_by_herald": prior.saved(link),
        }

    results = {}
    for title, initial in (("herald", prior.I2), ("tilt", gates[2 * port + 1])):
        for h in (4, 5):
            raw = receipt[title][str(h)]["return_law"]
            prior.require(
                prior.saved(prior.read(groups[h], words, fw, bw, initial=initial))
                == raw,
                "replay",
            )
            m, overlap = recover(raw)
            vectors = projectors @ initial[:, groups[h][0][1]]
            np.testing.assert_allclose(
                m, vectors.conj() @ vectors.T, atol=1e-10, rtol=0
            )
            d = {"least_weight": float(round(min(m.diagonal().real), 8))}
            charts = surfaces(overlap)
            for chart, faces in charts.items():
                triangle = triples(m, faces)
                direct = [
                    np.trace(projectors[i] @ projectors[j] @ projectors[k])
                    for i, j, k in faces
                ]
                np.testing.assert_allclose(triangle, direct, atol=1e-9, rtol=0)
                check(
                    min(abs(m[i, j]) for t in faces for i, j in boundary(t)) > 0.03,
                    "small overlap",
                )
                angles = np.angle(triangle) / np.pi
                d[chart] = {
                    "face_phase_over_pi": np.round(angles, 8).tolist(),
                    "sum_in_turns": float(round(sum(angles) / 2, 8)),
                }
            results[f"{title}_{h}"] = d
    return {
        "release": source["release"],
        "run": source["run"],
        "run_sha256": RUN_HASH,
        "returns_sha256": INPUT_HASH,
        "contacts": source["gates"],
        "faces": charts,
        "panels": results,
        "controls": controls,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest", type=Path, help="verify the radius-3000 run manifest"
    )
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    record = compare(inputs(opts.manifest))
    out = (
        "{\n"
        + ",\n".join(f'  "{k}": {json.dumps(v)}' for k, v in record.items())
        + "\n}\n"
    )
    target = HERE / "record.json"
    if opts.write:
        target.write_text(out)
    check(target.read_text() == out, "changed record")
    print(record["controls"])
    for k, v in record["panels"].items():
        print(k, v["native"]["sum_in_turns"], v["weak"]["sum_in_turns"])
