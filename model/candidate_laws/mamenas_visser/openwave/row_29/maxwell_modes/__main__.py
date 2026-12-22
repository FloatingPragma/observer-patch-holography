"""Compare the OPH uniform-mode implication with winding, rank and phase on the same pentagons."""

from functools import cache
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from ...clock_readout import run_cli
from ...observer_metrology.field import instrument as ring
from ...observer_metrology.field import live

FIELD = Path(__file__).resolve().parents[2] / "observer_metrology" / "field"
RETURN_RADIUS = np.sqrt(2 * ring.N) * ring.RADIUS
TIMES = (1, 2, 3)


@cache
def tape(name):
    data = gzip.decompress((FIELD / (name + "counts.json.gz")).read_bytes())
    digest = hashlib.sha256(data).hexdigest()
    if digest != json.loads((FIELD / (name + "results.json")).read_bytes())["histograms_sha256"]:
        raise ValueError("wrong source histogram")
    return json.loads(data), digest


def magnitude(z, radius):
    return [max(0.0, abs(z) - radius - 1e-11), abs(z) + radius + 1e-11]


def disk_amplitude(counts, corrections, ticks):
    records = np.array([ring.quadrature(row) for row in counts])
    if corrections is None:
        return records.sum() / np.sqrt(ring.N), RETURN_RADIUS
    phase, errors, spin = corrections
    # |exp(ix)-exp(iy)| <= |x-y|. Local amplitudes are bounded using these very counts.
    original_upper = np.minimum(1, np.abs(records) + np.sqrt(2) * ring.RADIUS)
    within = np.dot(original_upper, errors) * ticks / np.sqrt(ring.N)
    return np.dot(np.exp(1j * spin * ticks * phase), records) / np.sqrt(ring.N), RETURN_RADIUS + within


def fields(lab, arm, demodulate):
    phases = np.array([ring.quadrature(pair) for pair in lab["calibration_XY"]])
    angle_radius = np.arcsin(np.sqrt(2) * ring.RADIUS / np.abs(phases))
    table = lab["arms"][arm]
    result = {}
    for spin in (1, -1):
        correct = (-np.angle(phases), angle_radius, spin) if demodulate else None
        returns = {
            (r["winding"], t): disk_amplitude(r["local_ternary_XY"][str(t)], correct, t)
            for r in table["clocks"]
            if r["spin"] == spin
            for t in TIMES
        }
        z = [returns[0, t] for t in TIMES]
        curvature = magnitude(z[2][0] - 2 * z[1][0] + z[0][0], z[2][1] + 2 * z[1][1] + z[0][1])
        w0, w1 = returns[0, 1], returns[1, 1]
        split = magnitude(w1[0] - w0[0], w1[1] + w0[1])
        tags = {
            r["winding"]: ring.measured_translation(r["adjacent_XX_XY"])
            for r in table["wavelengths"]
            if r["time"] == 0 and r["spin"] == spin
        }
        delta = magnitude(tags[1] - tags[0], np.sqrt(2) * ring.N * ring.RADIUS)
        result[str(spin)] = {
            "homogeneous_second_difference_99": curvature,
            "winding_1_minus_0_one_word_99": split,
            "initial_spatial_tag_difference_99": delta,
        }
    return result


def polarization(lab):
    observations = lab["biased"]["source_banks"]
    probes = {
        (r["direction"], r["tilt"]): live.rates(np.asarray(r["visits_and_far"])) for r in observations
    }
    mat = live.response_matrix({name: live.signed_gain(probes, name) for name in ("x", "y", "held")})
    phases = lab["phase"]

    def signed(tag, mode, axes):
        table = np.asarray(phases[tag][mode][axes]).sum(axis=(0, 1, 2, 3))
        return (table[0, 0] + table[1, 1] - table[0, 1] - table[1, 0]) / live.STARTS

    contrasts = {}
    for mode in ("near", "native_far", "coherent_far", "measured_then_exchanged"):
        re = (signed("0", mode, "XX") - signed("180", mode, "XX")) / 2
        im = (signed("90", mode, "XY") - signed("270", mode, "XY")) / 2
        contrasts[mode] = {
            "XX_99": [re - 2 * live.RADIUS, re + 2 * live.RADIUS],
            "XY_99": [im - 2 * live.RADIUS, im + 2 * live.RADIUS],
        }
    return {"far_tilt_determinant_99": mat["determinant_interval"], "phase_contrasts": contrasts}


def run():
    """Re-decode both fixed field tapes with all zero-mode and polarization controls matched by address."""
    words, ring_digest = tape("")
    source, live_digest = tape("live_")
    ring_receipt = json.loads((FIELD / "results.json").read_bytes())
    live_receipt = json.loads((FIELD / "live_results.json").read_bytes())
    combined_error = 0.01 * (
        ring_receipt["bounded_functions"] / ring_receipt["budget"]
        + live_receipt["bounded_function_upper"] / live_receipt["budget"]
    )
    if combined_error > 0.01:
        raise ArithmeticError("the joint counting allowance exceeds one percent")
    details = [r for r in words if r["detailed"]]
    rows = []
    for material, contacts in zip(details, source, strict=True):
        if (material["level"], material["root"], material["cell"], material["ports"]) != (
            contacts["level"],
            contacts["root"],
            contacts["cell"],
            contacts["ordered_ports"],
        ):
            raise ValueError("polarization and winding pentagons differ")
        for idx, (lab, live_lab) in enumerate(zip(material["labs"], contacts["labs"], strict=True)):
            arms = {
                name: fields(lab, arm, demod)
                for name, arm, demod in (
                    ("native", "native", False),
                    ("native_clock_corrected", "native", True),
                    ("compensated_guide", "compensated", False),
                    ("gapped_guide", "gapped", False),
                )
            }
            pol = polarization(live_lab)
            if pol["far_tilt_determinant_99"][0] <= 0:
                raise ArithmeticError("the positive rank premise was lost")
            for name, modes in arms.items():
                for measured in modes.values():
                    if (measured["homogeneous_second_difference_99"][0] > 0) != (
                        name in ("native", "gapped_guide")
                    ):
                        raise ArithmeticError("zero-mode controls did not discriminate")
                    if (measured["winding_1_minus_0_one_word_99"][0] > 0) != (
                        name in ("compensated_guide", "gapped_guide")
                    ):
                        raise ArithmeticError("moving and uniform records do not separate as expected")
                    if measured["initial_spatial_tag_difference_99"][0] < 1:
                        raise ArithmeticError("the native winding instrument did not resolve its source")
            rows.append(
                {
                    "level": material["level"],
                    "root": material["root"],
                    "cell": material["cell"],
                    "ports": material["ports"],
                    "ring_seed": ring_receipt["seeds"][idx],
                    "live_seed": live.SEEDS[idx],
                    "arms": arms,
                    **pol,
                }
            )
    return {
        "schema": "mv.openwave.29.maxwell_modes.v1",
        "ring_tape_sha256": ring_digest,
        "live_tape_sha256": live_digest,
        "joint_count_failure_upper": combined_error,
        "summary": rows,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
