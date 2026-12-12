"""A scalar measured before the tag is introduced, and an independent gradient test."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from ....row_27.pentagon_light.local_response import response as pulse
from ....receipts import matches
from ..boundary import HEIGHT, KAPPA, G, images
from ..cone.lattice import DIRECTIONS, sector_matrix
from ..cone.measure import factor
from ..measure import clean

HERE = Path(__file__).resolve().parent
FACES = (4, 9, 43, 21)
DEPTHS = (2, 4, 6, 8)
MAGNETIC = 10**12


def coordinate(magnetic):
    """Recover the face 1/Ω response from a circulation and its raw magnetic returns."""
    electric = 1 + np.cumsum(magnetic, axis=0) / (3 * MAGNETIC)
    return pulse.cost(electric * pulse.DIVISIONS)


def error():
    # The pulse cost has zero gain on the static component, so the
    # initial 1 is exact for either the seam or the circulating profile.
    eta = pulse.bounds()["two_link_ideal_error"] / 2
    dk = eta + (400 / 3) / (2 * pulse.DIVISIONS)
    dp = eta + (400 / 3) * (2 * pulse.ORDERS) / (6 * MAGNETIC)
    potential = 12 * dp + 24 * dk
    a, b, c, d = HEIGHT * np.array(DEPTHS)
    return dict(
        single=dk,
        face=dp,
        potential=potential,
        per_inverse_radius=[
            2 * potential / (G * (1 / a - 1 / c)),
            2 * potential / (G * (1 / b - 1 / d)),
        ],
    )


def acquire():
    s = pulse.Survey(4)
    det = pulse.Detector(s)
    cert = pulse.verify(det.ch)
    existing = json.loads((pulse.HERE / "readings.json").read_bytes())
    assert (
        cert == existing["certificate"] and det.digests == existing["collider_sha256"]
    )
    assert [s.reverse[0, n] for n in DEPTHS] == list(FACES)
    loops = [pulse.rim(s, f) for f in FACES]
    ids = [det.idx[tuple(sorted(e))] for loop in loops for e in loop]
    signs = np.array([1 if i < j else -1 for loop in loops for i, j in loop])
    j = np.arange(len(ids))
    E = np.zeros((det.ch.S, len(ids)))
    E[ids, j] = signs
    B = np.zeros((det.ch.F, len(ids)))
    focus = [det.faces[f] for f in FACES]
    assert np.array_equal(
        E.reshape(det.ch.S, -1, 6).sum(axis=2), det.ch.C[:, focus].toarray()
    )
    counters = np.empty((2 * pulse.ORDERS + 1, len(FACES), 7), dtype=np.int64)
    for n in range(len(counters)):
        # One additional loop on each face equals the superposed six linear
        # differences. Only the summed field is rounded on that experiment.
        counters[n, :, :6] = np.rint(
            E[ids, j].reshape(-1, 6) * signs.reshape(-1, 6) * pulse.DIVISIONS
        )
        counters[n, :, 6] = np.rint(
            B[np.repeat(focus, 6), j].reshape(-1, 6).sum(axis=1) * MAGNETIC
        )
        if n + 1 < len(counters):
            det.step.step(E, B)
    p = coordinate(counters[:, :, 6])
    k = pulse.cost(counters[:, :, :6].reshape(len(counters), -1)).reshape(-1, 6)
    for n, row in existing["examples"].items():
        assert counters[int(n), 1, :6].tolist() == row[:6]
    assert np.max(abs(k[1] - existing["costs_one"])) < 1e-9
    return np.column_stack([p, k.sum(axis=1)]), dict(
        face_order=FACES,
        cycles=[[a for a, b in loop] for loop in loops],
        electric_divisions=pulse.DIVISIONS,
        magnetic_divisions=MAGNETIC,
        counters_shape=list(counters.shape),
        counter_sha256=sha256(counters.astype("<i8").tobytes()).hexdigest(),
        magnetic_examples={
            str(n): counters[n, :, 6].tolist() for n in (0, 1, 2, 128, 2240)
        },
        errors=error(),
        manifest_sha256=existing["manifest_sha256"],
        archive_sha256=existing["archive_sha256"],
    )


def sector(fan, wall):
    """Independent diagonal and single-leg sums. No two-step paths enter."""
    data = np.zeros((len(DEPTHS), 2))
    for j in range(fan // 2 + 1):
        mat, row = sector_matrix(fan, wall, j)
        lam, u = eigh(mat)
        assert 0 < lam[0] and lam[-1] < 9 + 1e-9
        scale = (1 if j == 0 or 2 * j == fan else 2) / fan
        inv = scale / np.sqrt(lam * (1 - lam / 36))

        def value(pos):
            i, z = row(pos)
            return u[i] * z

        for r, n in enumerate(DEPTHS):
            x = np.array([n // 2, n // 2])
            v = value(x)
            d = np.array([value(x + t) - v for t in DIRECTIONS])
            data[r, 0] += (abs(v) ** 2) @ inv
            data[r, 1] += (abs(d) ** 2).sum(axis=0) @ (inv / lam)
    return data


def prediction(samples):
    """Two components + their sum. No readout of a material exposure."""
    radii = HEIGHT * np.array(DEPTHS)
    parts = samples * np.array([12.0, -4.0])
    potential = parts.sum(axis=1)
    drop = parts[:-2] - parts[2:]
    difference = radii[2:] - radii[:-2]
    raw = (drop / difference[:, None]).sum(axis=1)
    secant = drop / (G * (1 / radii[:-2] - 1 / radii[2:])[:, None])
    return dict(
        p_and_sum_k=samples.tolist(),
        potential=potential.tolist(),
        direct_gradient=raw.tolist(),
        per_inverse_radius=secant.sum(axis=1).tolist(),
        by_channel=secant.tolist(),
    )


def run():
    data, hardware = acquire()
    sphere = prediction(data)
    # Wall 20 and depth six coincide with the independent c5 source test.
    wall = 20
    six = sector(6, wall)
    wedges = {str(f): prediction(sector(f, wall) - six) for f in (4, 5)}
    # Flat normalization, fixed before looking up any material response.
    k2 = float(images(576)[0][3])
    alpha = {str(q): q * q / (4 * KAPPA) for q in (1, -3)}
    strength = {q: a * math.exp(-a * k2) * G / 192 for q, a in alpha.items()}
    for row in [sphere, *wedges.values()]:
        row["predicted_inward"] = {
            q: (c / G * np.array(row["direct_gradient"])).tolist()
            for q, c in strength.items()
        }
    book = json.loads((HERE.parent / "cone/measurements.json").read_bytes())
    survey = next(r for r in book["spheres"] if r["level"] == 4)
    assert survey["archive_sha256"] == hardware["archive_sha256"]
    tests = [next(r for r in survey["readings"] if r["face"] == f) for f in FACES[1:-1]]
    sphere["material_inward"] = {
        q: [r["tags"][q]["inward"] for r in tests] for q in strength
    }
    sphere["scaled_material_over_flat_coefficient"] = {
        q: [r["tags"][q]["scaled_inward"] / c for r in tests]
        for q, c in strength.items()
    }
    assert all(x > 0 for x in sphere["direct_gradient"])
    energy = json.loads((HERE.parent / "energy/energy.json").read_bytes())
    control = next(r for r in energy["cones"] if r["wall"] == wall)
    assert control["depth"] == DEPTHS[2]
    for i, k in enumerate(("4", "5")):
        arms = control["material"]
        wedges[k]["scaled_material_over_flat_coefficient"] = {
            q: (arms[q]["radial_coefficients"][i] - arms[q]["radial_coefficients"][2])
            / c
            for q, c in strength.items()
        }
    return clean(
        dict(
            hardware=hardware,
            release=survey["release"],
            seed=survey["seed"],
            depth_order=DEPTHS,
            centred_at=DEPTHS[1:-1],
            flat_two_hop=k2,
            prefactors=strength,
            sphere=sphere,
            wall=wall,
            wedges=wedges,
            energy_ratio=control["ratio"],
            smooth_coefficients=[factor(6 / p) for p in (4, 5)],
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Pulse replay needs assertions")
    output = run()
    if cli.parse_args().verify:
        assert matches(HERE / "scalar.json", output)
        print(
            "Verified the scalar survey at four centers and the two wedge comparisons."
        )
    else:
        print(json.dumps(output, indent=2, allow_nan=False))
