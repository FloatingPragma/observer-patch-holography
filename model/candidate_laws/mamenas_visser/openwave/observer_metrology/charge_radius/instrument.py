"""Charge-profile interferometer on a returned three-port material face."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser_family_measurements.family_discriminators.shared_frames.orbits import (
    oriented_group,
)
from model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication import (
    __main__ as held,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import material

SHOTS = 2**21
SEEDS = (438731, 882233)
CONFIDENCE_BANKS = 200_000
SUPPORT = Path(held.__file__).with_name("bookings.json")
PROTOCOL = Path(__file__).with_name("PROTOCOL.frozen.txt")


def source(archive=None):
    raw = SUPPORT.read_bytes()
    rows = json.loads(raw)
    if archive is not None and held.capture(archive) != rows:
        raise ValueError("The held words differ from the original archive")
    return rows["cells"], sha256(raw).hexdigest()


def apparatus():
    vectors = law.port_vectors()[0]
    sides = [np.linalg.norm(vectors[a] - vectors[b]) for a, b in law.LABELLING]
    if not np.allclose(sides, sides[0]):
        raise ValueError("Unequal edges on the charge chart")
    _, rotations = oriented_group()
    directions = rotations[:, 0, :]
    if not np.allclose(directions.T @ directions / len(directions), np.eye(3) / 3):
        raise ValueError("The orientational second moment is anisotropic")
    return vectors / sides[0], directions


def intensities(amplitude):
    r = np.real(amplitude).mean()
    i = (abs(amplitude) ** 2).mean()
    return np.array([(1 + i + 2 * r) / 4, (1 + i - 2 * r) / 4, (1 - i) / 2])


def draw(probabilities, determinant, rng, starts=SHOTS):
    p = np.asarray(probabilities, dtype=float)
    if (
        min(p) < -1e-12
        or abs(p.sum() - 1) > 1e-12
        or not -1e-13 <= determinant <= 1 + 1e-13
    ):
        raise ValueError("Invalid optical or determinant probability")
    p = np.maximum(p, 0)
    p = np.outer([determinant, 1 - determinant], p / p.sum()).ravel().round(13)
    return rng.multinomial(starts, p / p.sum()).reshape(2, -1).tolist()


def count_face(points, weights, marks, directions, fidelity, rngs, origin):
    centre = (
        np.average(points, axis=0, weights=weights)
        if origin == "maintenance"
        else points.mean(axis=0)
    )
    x = points - centre
    distance_sq = np.square(x).sum(axis=1)
    q = np.array(marks) - 1 / 3
    projections = directions @ x.T
    moment = float(q @ distance_sq)
    remainder = float(np.mean((projections**4) @ abs(q)) / 24)
    if max(distance_sq) > 1 + 1e-12:
        raise ValueError("Radial mask outside the calibrated aperture")
    records = [{}, {}]

    def measure(key, p, det=fidelity):
        for lab, rng in zip(records, rngs, strict=True):
            lab[key] = draw(p, det, rng)

    mask = np.exp(1j * np.arccos(np.clip(distance_sq, 0, 1)))
    measure("radius", intensities(np.array([mask @ q / 3])))
    for k in (0, 1, 2):
        phase = np.exp(1j * k * projections)
        a = phase @ q / 3
        strength = float(np.mean(abs(a) ** 2))
        measure("wave" + str(k), intensities(a))
        measure("counts" + str(k), [strength, 1 - strength])
        if k == 1:
            measure("reverse", intensities(-a))
            measure("common_gain", intensities(phase.mean(axis=1) / 3))
            measure("prepared_colour", intensities(a), 1.0)
            measure("mixed_colour", intensities(a), 1 / 27)
    which = float(q @ q / 9)
    measure("which_path", [which, 1 - which])
    measure("empty", [0.0, 1.0])
    return {
        "weights": list(map(int, weights)),
        "moment_geometry": round(moment, 12),
        "taylor_remainder": round(remainder, 12),
        "labs": records,
    }


def acquire(archive=None):
    rows, digest = source(archive)
    vertices, directions = apparatus()
    faces = list(cell().faces())
    rngs = [np.random.default_rng(s) for s in SEEDS]
    calibration = []
    for rng in rngs:
        gains = {}
        for name, gain in (("empty_port", -1 / 3), ("marked_port", 2 / 3)):
            gains[name] = [
                draw(intensities(np.array([gain])), 1.0, rng)[0] for _ in rows
            ]
        calibration.append(gains)
    data = []
    for row in rows:
        word = sphere.first_word(row)
        tape = sphere.steps(row)
        record = {k: row[k] for k in ("level", "cell", "root")}
        record["faces"] = {}
        for count, target in ((1, "neutron"), (2, "proton")):
            ports = next((f for f in faces if sum(word[p] for p in f) == count), None)
            if ports is None:
                record["faces"][target] = {"reason": "no eligible sharp face"}
                continue
            marks = [word[p] for p in ports]
            stocks = [material(tape, p, word[p], np.sqrt(2.0)) for p in ports]
            weights = [len(fired) for _, fired in stocks]
            polarization = np.stack([u.real[:, 0] for u, _ in stocks])
            fidelity = float(abs(np.linalg.det(polarization)) ** 2 / 6)
            face = {
                "ports": list(ports),
                "marks": marks,
                "effort": weights,
                "product_determinant_probability": round(fidelity, 13),
                "arms": {},
            }
            for origin in ("geometry", "maintenance"):
                if origin == "maintenance" and sum(weights) == 0:
                    face["maintenance_refusal"] = "all three recorded efforts zero"
                    continue
                face["arms"][origin] = count_face(
                    vertices[list(ports)],
                    weights,
                    marks,
                    directions,
                    fidelity,
                    rngs,
                    origin,
                )
            record["faces"][target] = face
        data.append(record)
    return {
        "schema": "oph.mv.nucleon_charge_profile.v1",
        "seeds": list(SEEDS),
        "shots": SHOTS,
        "input_sha256": digest,
        "protocol_sha256": sha256(PROTOCOL.read_bytes()).hexdigest(),
        "calibration": calibration,
        "cells": data,
    }
