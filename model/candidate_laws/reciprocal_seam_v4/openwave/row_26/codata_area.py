"""Dimensionless stationarity test and separate external CODATA benchmarks."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
COUNTS = OUT.with_name("crossing_bit.json")
NIST = "https://physics.nist.gov/cuu/Constants/Table/allascii.txt"
# 2022 adjustment, SI, nominal and one standard uncertainty.
NEWTON = (6.67430e-11, 0.00015e-11)
ELECTRON = (9.1093837139e-31, 0.0000000028e-31)
MASS_RATIO = (1836.152673426, 0.000000032)
ALPHA = (7.2973525643e-3, 0.0000000011e-3)
LIGHT, PLANCK, ELEMENTARY = 299792458, 6.62607015e-34, 1.602176634e-19
DET = (1 + 1 / sqrt(5)) ** 2 * (1 - 2 / sqrt(5))
AREA = 4 * pi / (5 * DET)
GAIN = 25.84


def inferred_strength(weighted_slope, entropy):
    """Input is T in *squared reduced Compton* units. No Newton constant."""
    if not entropy:
        raise ValueError("No strength calibration at zero entropy slope")
    return -AREA * weighted_slope / (4 * entropy)


def sources():
    """Before B at 23, from the recorded simulated low and high counts."""
    data = json.loads(COUNTS.read_bytes())
    out = {}
    for line in data["samples"]:
        if line["arm"] not in ("F", "R") or line["link"] != "23" or line["phase"] != 0:
            continue
        low, high = (odd + kept for _, _, _, odd, kept in line["panels"])
        delta = (high - low) / data["copies_per_panel"]
        radius = data["simultaneous_99_error_per_difference"]
        out[line["arm"]] = dict(
            estimated_nats=delta * log(19 / 11),
            lower_99_nats=(delta - radius) * log(19 / 11),
            upper_99_nats=(delta + radius) * log(19 / 11),
        )
    return out


def benchmark(proton, lower_source):
    """Held external scale. Endpoint box is a sensitivity check, not a joint CI."""

    def read(pair, side):
        return pair[0] + side * pair[1]

    def values(side):
        mass = read(ELECTRON, side) * (read(MASS_RATIO, side) if proton else 1)
        strength = 2 * pi * read(NEWTON, side) * mass**2 / (PLANCK * LIGHT)
        return strength, strength / read(ALPHA, -side)

    strength, ratio = values(0)
    mass = ELECTRON[0] * (MASS_RATIO[0] if proton else 1)
    unit = PLANCK / (2 * pi * mass * LIGHT)
    low, high = values(-1), values(1)
    entropy = log(19 / 11) / 6144
    area = -4 * strength * entropy
    limit = abs(area) / (AREA * GAIN)
    return dict(
        reduced_compton_m=unit,
        alpha_G=strength,
        alpha_G_box=[low[0], high[0]],
        relative_box_radius=max(1 - low[0] / strength, high[0] / strength - 1),
        gravity_over_electric=ratio,
        ratio_box=[low[1], high[1]],
        area_loss_per_nat=4 * strength,
        binary_area=area,
        binary_T=area / AREA,
        per_chord_sign_scale=limit,
        per_chord_sign_scale_m2=limit * unit**2,
        per_chord_scale_lower_inputs=4 * low[0] * lower_source / (AREA * GAIN),
    )


def report():
    measured = sources()
    lower = min(x["lower_99_nats"] for x in measured.values())
    return dict(
        scope="2022 CODATA external benchmarks only. No measured geodesic response.",
        constants=NIST,
        counts_sha256=sha256(COUNTS.read_bytes()).hexdigest(),
        det_gram=DET,
        area_gain=AREA,
        per_chord_gain_bound=AREA * GAIN,
        binary_nats=log(19 / 11) / 6144,
        before_B_at_23=measured,
        electron=benchmark(False, lower),
        proton=benchmark(True, lower),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
