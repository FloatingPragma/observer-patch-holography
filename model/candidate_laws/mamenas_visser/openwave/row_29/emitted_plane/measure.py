"""Join two native emission lines to geometric polarization reads on one retained link."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation.reference import operators
from ...clock_readout import angle_read, signed_error
from ...gravity_geometry.row28_level.level202_gateway import check
from ...row_02.acquisition import analyzers, histogram, projector
from ...row_09.native_energy_transfer.__main__ import references

HERE = Path(__file__).resolve().parent
REACH = HERE.parent / "level202_reach" / "records.json.gz"
SHOTS = 2**24
FAMILY = 512
SEEDS = (2026126041, 2026126059)
IDENTITY = np.eye(6)


def chord_in_receiver_frame(source, destination):
    """Outward-rounded chord direction in the receiving triplet's local chart."""
    data = json.loads((check.HERE / "inputs.json").read_bytes())
    check.verify_inputs(data)
    geometry = check.Sphere(data)
    n = geometry.center(202, destination)
    chord = check.unit(check.sub(n, geometry.center(202, source)))
    z = n[2]
    hi = max(abs(z[0]), abs(z[1]))
    lo = min(abs(z[0]), abs(z[1])) if z[0] * z[1] > 0 else 0
    if 10 * lo > 9 * check.S:
        ref = (check.ONE, check.ZERO, check.ZERO)
    elif 10 * hi < 9 * check.S:
        ref = (check.ZERO, check.ZERO, check.ONE)
    else:
        raise ArithmeticError("Unresolved receiver chart orientation")
    x = check.unit(check.cross(ref, n))
    y = check.cross(n, x)
    components = [check.dot(chord, axis) for axis in (x, y, n)]
    assert max(b - a for a, b in components) < check.S // 10**90
    vector = np.array([float(Fraction(a + b, 2 * check.S)) for a, b in components])
    return np.r_[vector / np.linalg.norm(vector), np.zeros(3)]


def held_source(ground, launched, gateway):
    """Cool the original donor and record its actual emitted state at the gateway."""
    plane = candidate.SECTORS[0] - projector(ground)
    initial = np.outer(ground, launched)
    rays = []
    for sign in (0, 1):
        turn = sum(operators(0, 1, sign))
        wave = turn @ ((initial + (1 - 2 * sign) * initial.T) / 2) @ turn.T
        emitted = plane @ wave @ ground.conj()
        assert abs(np.vdot(emitted, emitted).real - 0.25) < 2e-14
        group = []
        for bit in (0, 1):
            u = sum(operators(*gateway, bit))
            np.testing.assert_allclose(u, IDENTITY, atol=2e-14, rtol=0)
            pair = np.outer(emitted, ground)
            passed = u @ ((pair + (1 - 2 * bit) * pair.T) / 2) @ u.T
            incoming = plane @ (ground.conj() @ passed)
            assert abs(np.vdot(incoming, incoming).real - 0.0625) < 2e-14
            group.append(incoming)
        rays.append(group)
    return np.array(rays)


def bank(lab, launched, analyzer):
    # Keep the original emission sign, the retained link sign and every refusal.
    data = np.zeros((2, 7))
    for sign, rays in enumerate(launched):
        data[sign, 0] = 0.25
        for bit, ray in enumerate(rays):
            arrival = float(np.vdot(ray, ray).real)
            bright = abs(np.vdot(analyzer, ray)) ** 2
            data[sign, 3 * bit + 1 : 3 * bit + 4] = [
                0.125 - arrival,
                arrival - bright,
                bright,
            ]
    nominal = np.maximum(data.ravel(), 0.0)
    np.testing.assert_allclose(nominal.sum(), 1.0, atol=2e-14, rtol=0)
    return lab.multinomial(SHOTS, nominal / nominal.sum()).reshape(data.shape)


def observed(counts):
    bright = counts[:, [3, 6]].sum()
    enrolled = bright + counts[:, [2, 5]].sum()
    # Propagate joint-frequency bounds through the independent arrival denominator.
    eps = signed_error(SHOTS, FAMILY)
    coverage = [
        max(0.0, (bright / SHOTS - eps) / (enrolled / SHOTS + eps)),
        min(1.0, (bright / SHOTS + eps) / (enrolled / SHOTS - eps)),
    ]
    return {
        "counts": counts.tolist(),
        "arrivals": int(enrolled),
        "bright": int(bright),
        "conditional_bright": float(bright / enrolled),
        "conditional_bright_99": coverage,
    }


def clock(lab, g, e):
    state = projector((g + e) / math.sqrt(2))
    arrived = candidate.channel(operators(0, 1, 1), state)
    counts = {
        axis: histogram(
            lab,
            [
                candidate.probability(arrived, effect)
                for effect in analyzers(g, e, axis)
            ],
            SHOTS,
        )
        for axis in ("X", "Y")
    }
    a, b = angle_read(counts, FAMILY)
    return {"quadratures": counts, "gap_99": [-b, -a]}


def run():
    raw = REACH.read_bytes()
    data = json.loads(gzip.decompress(raw))
    (owner, p), (peer, q) = data["probe"]["receipts"]["native_inert"]["path"][-2:]
    assert p == 0
    assert all(
        np.array_equal(frame[p], -frame[q]) for frame in candidate.port_vectors()
    )
    wave_axis = chord_in_receiver_frame(int(owner), int(peer))
    (modes, levels) = references()[0][0]
    g, a, b = modes.T
    assert abs(g.T @ g) < 2e-14
    plane = 1.0 - abs(np.vdot(wave_axis, g)) ** 2
    assert plane >= 0.5 - 3e-14
    exact = [float(abs(np.vdot(wave_axis, ray)) ** 2) for ray in (a, b)]
    np.testing.assert_allclose(sum(exact), plane, atol=2e-14, rtol=0)
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        rows = []
        for index, e in enumerate((a, b), 1):
            transported = held_source(g, e, (p, q))
            clock_read = clock(rng, g, e)
            longitudinal = observed(bank(rng, transported, wave_axis))
            selected_line = observed(bank(rng, transported, e))
            assert clock_read["gap_99"][0] < levels[index] < clock_read["gap_99"][1]
            assert (
                longitudinal["conditional_bright_99"][0]
                < exact[index - 1]
                < longitudinal["conditional_bright_99"][1]
            )
            assert selected_line["bright"] == selected_line["arrivals"]
            rows.append(
                {
                    "line": index,
                    "clock": clock_read,
                    "longitudinal": longitudinal,
                    "emitter_cold_receiver_same_line": selected_line,
                }
            )
        assert rows[0]["clock"]["gap_99"][1] < rows[1]["clock"]["gap_99"][0]
        lower = sum(row["longitudinal"]["conditional_bright_99"][0] for row in rows)
        assert lower > 0.5
        # Test the same terminal axis on independently supplied exact transverse and longitudinal states.
        direction = wave_axis[:3]
        x = np.eye(3)[np.argmin(abs(direction))]
        perpendicular = np.cross(direction, x)
        perpendicular /= np.linalg.norm(perpendicular)
        test_rays = [
            np.r_[perpendicular, np.zeros(3)],
            np.r_[np.cross(direction, perpendicular), np.zeros(3)],
            wave_axis,
        ]
        controls = [
            int(rng.binomial(SHOTS, min(1.0, abs(np.vdot(wave_axis, ray)) ** 2)))
            for ray in test_rays
        ]
        assert controls == [0, 0, SHOTS]
        labs.append(
            {
                "seed": seed,
                "records": rows,
                "longitudinal_sum_lower_99": lower,
                "supplied_transverse_transverse_longitudinal_calibration": controls,
            }
        )
    return {
        "reach_sha256": sha256(raw).hexdigest(),
        "source": [owner, p],
        "receiver": [peer, q],
        "source_clock_ports": [0, 1],
        "geometric_receiver_axis": wave_axis.tolist(),
        "starts_per_station_per_arm": SHOTS,
        "reference_clock_gaps": levels[1:].tolist(),
        "longitudinal_acceptance_exact": exact,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    out = HERE / "results.json"
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        with out.open("x") as f:
            f.write(data)
    elif json.loads(out.read_bytes()) != result:
        raise ValueError("Emitted plane records differ")
    print(result["reference_clock_gaps"], result["longitudinal_acceptance_exact"])


if __name__ == "__main__":
    main()
