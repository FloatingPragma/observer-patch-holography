"""Integer certificates for the local finite instruments in CUTOFF.md.

A dimension or alphabet too large to materialize is specified by its exponent.
This module constructs no oscillator arrays and reads no simulated trajectory.
"""
from __future__ import annotations


def _ceil_log2(n: int) -> int:
    return (n - 1).bit_length()


def _budget(level: int, gates: int, energy: int, moment: int, gain_bits: int) -> dict:
    # Each of the three errors is at most 2**(-precision).
    precision = gain_bits + level + 8
    oscillator = _ceil_log2(16 * gates**2 * energy) + 2 * precision
    radius = (_ceil_log2(2 * gates * moment) + precision + 1) // 2
    pitch = precision + _ceil_log2(gates**2 * (1 + gates * moment))
    # 2**(1+radius+pitch) interior bins, two tails. Count one extra overflow flag.
    pointer = 2 + radius + pitch
    return {
        "max_log2_calibration_gain": gain_bits,
        "negative_log2_error_per_term": precision,
        "oscillator_bits": oscillator,
        "log2_pointer_radius": radius,
        "negative_log2_pointer_spacing": pitch,
        "pointer_bits": pointer,
        "joint_record_bits_upper_bound": gates * (pointer + 1),
        "max_local_kraus_index_bits": 4 * oscillator + pointer + 1,
        "error_upper_bound": f"3/2^{level + 8}",
    }


def audit(level: int) -> dict:
    """Bounds for each fixed load preparation and any lag through m rounds."""
    if type(level) is not int or level < 0:
        raise ValueError("level must be a nonnegative integer")
    count = 20 * 4**level
    corners, edges = count // 2 + 2, 3 * count // 2
    rounds = (4 + level) * 4**level
    gates = 2 * rounds * (2 * edges + corners) + 5 * corners
    gain = 81 * (1 + 6 * rounds)
    energy = gain**2 * (37 + 5 * rounds) * corners
    moment = 3 * energy + 3 * 2**level + 1
    extra = (rounds + 2) * corners
    more_gates = gates + extra + 1
    more_energy = 2 * (energy + gain**2 * (extra + 10_000**2))
    more_moment = 3 * more_energy + 2**(64 * (level + 1))
    clip = _ceil_log2(more_moment) + level + 8
    return {
        "level": level, "homes": count, "corners": corners, "edges": edges,
        "thermal_mean_number_before_truncation": 1, "rounds": rounds, "max_free_rounds": rounds, "max_gates": gates,
        "propagator_norm_bound": gain, "energy_bound": energy,
        "raw_second_moment_bound": moment, "max_probe_l1": gates**2,
        "raw": _budget(level, gates, energy, moment, 0),
        "calibrated": _budget(level, gates, energy, moment, (4 + level) * 2**level),
        "dispersion": {
            "max_gates": more_gates, "energy_bound": more_energy,
            "raw_second_moment_bound": more_moment, "log2_clip": clip,
            "min_log2_strength": -64 * (level + 1),
            **_budget(level, more_gates, more_energy, more_moment, clip),
        },
    }


if __name__ == "__main__":
    import json

    print(json.dumps([audit(level) for level in range(4)], indent=2))
