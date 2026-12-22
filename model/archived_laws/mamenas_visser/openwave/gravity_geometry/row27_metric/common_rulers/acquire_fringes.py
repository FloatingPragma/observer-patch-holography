"""Independent receiver-clock calibrations and matched terminal Ramsey comparisons."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
import acquire as acq

HERE = Path(__file__).resolve().parent
DESIGN = "0d4ded9c81f38c5534c4e353b6006659fd4f5926771c555d57a6bde3a955be6a"


def ordinary(data, sector):
    frames = {}
    for a, station in ((0, "east"), (5, "west")):
        panel = data["spin"][f"{station}-{a}-{sector}"]
        m = np.empty((3, 3))
        for x, row in enumerate(panel):
            for y, c in enumerate(row):
                m[y, x] = (c[5] - c[3]) / sum(c[3:])
        u, _, vh = np.linalg.svd(m)
        frames[a] = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vh)]) @ vh
    root = Rotation.from_matrix(frames[0]).as_rotvec()
    angle = np.linalg.norm(root)
    axis = root / angle
    x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    x /= np.linalg.norm(x)
    circ = (x - 1j * np.cross(axis, x)) / np.sqrt(2)
    return frames, angle, axis, circ


def active(edge, sect, law):
    ref = acq.rotations(*edge)[8, sect]
    if law == "slow" and tuple(edge) == (5, 11):
        return Rotation.from_rotvec(
            Rotation.from_matrix(ref).as_rotvec() / 2
        ).as_matrix()
    return ref


def control(data, sector, route):
    frames, angle, axis, circ = ordinary(data, sector)
    seed = (axis + circ) / np.sqrt(2)
    analyzers = []
    for word in range(4):
        k = word.bit_count()
        observed = np.eye(3)
        for q, edge in enumerate(acq.ROUTES[route][2:]):
            if word >> q & 1:
                observed = frames[edge[0]] @ observed
        undo = np.linalg.matrix_power(frames[0].T, k)
        analyzers.append(
            [
                observed @ undo @ seed,
                observed @ undo @ ((axis + 1j * circ) / np.sqrt(2)),
                observed @ seed,
            ]
        )
    return angle, seed, np.array(analyzers)


def probabilities(route, source, rel, sector, law, seed, analyzers):
    arr = np.zeros((4, 3, 2))
    for case, weight in enumerate(acq.SOURCES[source]):
        if weight == 0:
            continue
        v, s = acq.preparation(case, rel, sector, seed)
        for w in range(16):
            material = v.copy()
            p = weight
            for k, edge in enumerate(acq.ROUTES[route]):
                a, b = (acq.PORTS.index(i) for i in edge)
                hit = (
                    0.5
                    if s[a] != s[b]
                    else np.clip(
                        (1 - abs(np.vdot(material[a], material[b])) ** 2) / 2, 0, 0.5
                    )
                )
                if hit < 2e-13:
                    hit = 0
                if w >> k & 1:
                    p *= hit
                    for i in (a, b):
                        material[i] = active(edge, s[i], law) @ material[i]
                else:
                    p *= 1 - hit
            sw = w >> 2
            yes = np.clip(abs(analyzers[sw].conj() @ material[3]) ** 2, 0, 1)
            arr[sw, :, 1] += p * yes
            arr[sw, :, 0] += p * (1 - yes)
    return arr


def literal(rng, n, route, sector, law, seed, analyzers, setting):
    state0, sects = acq.preparation(1, 1, sector, seed)
    state = np.tile(state0, (n, 1, 1)).reshape(n * 4, 3)
    species = np.tile(sects, n)
    base = 4 * np.arange(n)
    word = np.zeros(n, dtype=np.uint8)
    for k, edge in enumerate(acq.ROUTES[route]):
        a, b = (base + acq.PORTS.index(i) for i in edge)
        hit = rng.random(n) < acq.formation.one_shot(state, species, a, b)
        if k >= 2:
            word |= hit.astype(np.uint8) << (k - 2)
        if law == "slow" and tuple(edge) == (5, 11):
            for i in (a, b):
                run = i[hit]
                for s in (0, 1):
                    selected = run[species[run] == s]
                    state[selected] = state[selected] @ active(edge, s, law).T
        else:
            acq.formation.apply_turn(
                state, species, *edge, a, b, hit.astype(np.uint8) * 8
            )
    p = abs((state[base + 3] * analyzers[word, setting].conj()).sum(axis=1)) ** 2
    yes = rng.random(n) < p
    return (
        np.bincount(2 * word + yes.astype(np.uint8), minlength=8).reshape(4, 2).tolist()
    )


def make():
    if acq.sha(HERE / "FRINGE.md") != DESIGN:
        raise ValueError("Changed terminal fringe protocol")
    with gzip.open(HERE / "records.json.gz", "rb") as f:
        data = json.load(f)
    grouped, direct = np.random.default_rng(65241089), np.random.default_rng(34025517)
    groups = {}
    few = {}
    cal = {}
    for rt in ("AB", "BA"):
        for s in (0, 1):
            angle, seed, analyzers = control(data, s, rt)
            cal[str(s)] = float(angle)
            for src in ("high", "low", "p1"):
                for r in (0, 1):
                    for law in ("native", "slow"):
                        key = f"{rt}-{s}-{src}-{r}-{law}"
                        p = probabilities(rt, src, r, s, law, seed, analyzers)
                        groups[key] = [
                            grouped.multinomial(
                                2**38, acq.normalize(p[:, j, :].ravel())
                            )
                            .reshape(4, 2)
                            .tolist()
                            for j in range(3)
                        ]
                        if src == "p1" and r:
                            few[key] = [
                                literal(direct, 2**16, rt, s, law, seed, analyzers, j)
                                for j in range(3)
                            ]
    return {
        "design_sha256": DESIGN,
        "reference_data_uncompressed_sha": hashlib.sha256(
            gzip.decompress((HERE / "records.json.gz").read_bytes())
        ).hexdigest(),
        "gaps": cal,
        "banks": groups,
        "literal": few,
        "grouped_starts": 2**38,
        "literal_starts": 2**16,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    result = make()
    path = HERE / "fringe-counts.json"
    if a.write:
        path.write_text(
            json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
        )
    elif result != json.loads(path.read_bytes()):
        raise ValueError("Held clock outcomes changed")
    print(
        "Complete Ramsey groups",
        len(result["banks"]),
        "literal groups",
        len(result["literal"]),
    )
