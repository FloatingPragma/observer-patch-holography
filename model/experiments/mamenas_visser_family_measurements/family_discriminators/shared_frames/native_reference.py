"""Read an archived local polarization as the single physical reference for a blinded colour bank."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_hypotheses import (
    sphere_replication,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)
from .orbits import MODES

SEEDS = (912097, 912103)
SHOTS = 2**24
RADIUS = float(np.sqrt(2 * np.log(2 * 32768 / 0.01) / SHOTS))
REFERENCE = 2  # g3 is the one named comparison template.


def read(probability, ray, rho, rng):
    match = np.vdot(ray, rho @ ray).real
    joint = np.outer(probability, [(1 + match) / 2, (1 - match) / 2])
    p = joint.ravel().round(13)
    if p.min() < -1e-12 or abs(p.sum() - 1) > 1e-10:
        raise ValueError("invalid joint local reference bank")
    p = np.maximum(p, 0)
    return rng.multinomial(SHOTS, p / p.sum()).reshape(4, 2).tolist()


def signature(hist):
    h = np.asarray(hist)
    return (
        np.array([np.dot([1, -1, 1, -1], h.sum(axis=1)), h[:, 0].sum() - h[:, 1].sum()])
        / SHOTS
    )


def execute(group, negative_hist):
    raw = Path(sphere_replication.__file__).with_name("bookings.json").read_bytes()
    source = json.loads(raw)
    modes = pair_modes()
    mats = np.stack([modes[k].reshape(3, 3) for k in MODES])
    marg = mats @ mats.conj().transpose(0, 2, 1)
    refs = group @ mats[REFERENCE] @ group.transpose(0, 2, 1)
    ov = abs(np.einsum("tij,rij->tr", mats.conj(), refs)) ** 2
    orbit = [negative_hist(o, 3, "shared") for o in ov]
    banks = [np.random.default_rng(s) for s in SEEDS]
    data = []
    levels = {}
    roots = {}
    for row in source["cells"]:
        level = str(row["level"])
        tables = levels.setdefault(
            level, {name: Counter() for name in ("native", "parked")}
        )
        face_set = roots.setdefault(level, set())
        sectors = sphere.first_word(row)
        record = {k: row[k] for k in ("level", "root", "cell")}
        if 0 not in sectors:
            record["refused"] = "no sector-zero port"
            for tally in tables.values():
                tally["cell_refusals"] += 1
            data.append(record)
            continue
        p = sectors.index(0)
        rotation, fired = rest.material(sphere.steps(row), p, 0, np.sqrt(2.0))
        record.update(port=p, fired=len(fired), arms={})
        for arm, ray in (("native", rotation @ np.eye(3)[0]), ("parked", np.eye(3)[0])):
            labs = []
            delivered = []
            for rng in banks:
                reference = {
                    tag: read(orbit[j], ray, marg[j], rng)
                    for j, tag in enumerate(MODES)
                }
                fits = {tag: signature(hist) for tag, hist in reference.items()}
                key = {
                    f"L{i + 1:02}": MODES[j]
                    for i, j in enumerate(rng.permutation(len(MODES)))
                }
                held = {}
                by_tag = {}
                for lot, tag in key.items():
                    i = MODES.index(tag)
                    bank = read(orbit[i], ray, marg[i], rng)
                    obs = signature(bank)
                    names = [
                        candidate
                        for candidate, v in fits.items()
                        if np.max(abs(obs - v)) <= 2 * RADIUS
                    ]
                    by_tag[tag] = names
                    held[lot] = {"counts": bank, "compatible": names}
                labs.append({"standards": reference, "held": held, "key": key})
                delivered.append(by_tag)
            tally = tables[arm]
            tally["cells"] += 1
            correct = 0
            for tag in MODES:
                a, b = (station[tag] for station in delivered)
                if a == b == [tag]:
                    tally["unique_correct"] += 1
                    correct += 1
                elif not a or not b:
                    tally["refused"] += 1
                elif tag not in a or tag not in b:
                    tally["incorrect"] += 1
                else:
                    tally["ambiguous_in_either"] += 1
            if correct == 8:
                tally["all_eight"] += 1
                if arm == "native":
                    face_set.add(row["root"])
            record["arms"][arm] = labs
        data.append(record)
    return {
        "schema": "oph.mv.material-colour-reference.v1",
        "seeds": list(SEEDS),
        "starts": SHOTS,
        "signed_radius": RADIUS,
        "source_sha256": sha256(raw).hexdigest(),
        "levels": levels,
        "root_faces_with_all_eight": {level: sorted(faces) for level, faces in roots.items()},
        "records": data,
    }
