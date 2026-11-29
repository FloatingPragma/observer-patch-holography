"""Read the two observers' complete word banks and recompute the complex Fourier contrasts."""

import argparse
import cmath
import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = {
    "native": (0, 0),
    "one_warm": (1, 1),
    "pair_warm": (0, 1),
    "every_booking_pair": (0, 0),
}


def apply_turn(v, a, b, s, theta):
    """Rodrigues action of the two N4 generators on one sector, in the addressed order."""

    def cross(x, y):
        return [
            x[(k + 1) % 3] * y[(k + 2) % 3] - x[(k + 2) % 3] * y[(k + 1) % 3]
            for k in range(3)
        ]

    ab = cross(a, b)
    axis = [
        -theta * (s * (x + y) / 4 + s * s * z / 8)
        for x, y, z in zip(a, b, ab, strict=True)
    ]
    angle = math.sqrt(sum(x * x for x in axis))
    if not angle:
        return v
    n = [x / angle for x in axis]
    projection = sum(x * y for x, y in zip(n, v, strict=True))
    return [
        math.cos(angle) * x
        + math.sin(angle) * y
        + (1 - math.cos(angle)) * z * projection
        for x, y, z in zip(v, cross(n, v), n, strict=True)
    ]


def source_readback(payload, port, prep):
    frame = [[complex(*x) for x in vector] for vector in prep["axes_axial_upper_cold"]]
    raw = [1.0, 0.0, 0.0]
    weak = [list(v) for v in frame]
    coordinates = payload["coordinates"][prep["sector"]]
    for a, b, (i, j), sign in payload["word"]:
        if int(port) in (a, b) and sign < 0:
            raw = apply_turn(
                raw, coordinates[i], coordinates[j], math.sqrt(2), payload["theta"]
            )
            weak = [
                apply_turn(
                    v,
                    coordinates[i],
                    coordinates[j],
                    payload["contrast"],
                    payload["theta"],
                )
                for v in weak
            ]
    alpha = [
        sum(z.conjugate() * x for z, x in zip(basis, raw, strict=True))
        for basis in frame
    ]
    calibrated = [complex(*v) for v in prep["raw_in_axial_upper_cold_frame"]]
    if max(abs(x - y) for x, y in zip(alpha, calibrated, strict=True)) > 1e-10:
        raise ValueError("formation tape does not reproduce raw polarimetry")
    for i in range(3):
        for j in range(3):
            overlap = abs(
                sum(x.conjugate() * y for x, y in zip(frame[i], weak[j], strict=True))
            )
            if abs(overlap - int(i == j)) > 1e-10:
                raise ValueError(
                    "weak word does not preserve its calibrated modal lines"
                )
    return alpha


def signed(bank, labels, shots):
    if len(bank) != 3 or any(len(row) != 3 for row in bank):
        raise ValueError("incomplete two-observer measurement")
    if (
        any(type(x) is not int or x < 0 for row in bank for x in row)
        or sum(map(sum, bank)) != shots
    ):
        raise ValueError("lost original launches")
    return sum(bank[0][b] - bank[1][b] for b in labels) / shots


def check(payload, raw):
    data = json.loads(gzip.decompress(raw))
    if data["seeds"] != [725301, 725302] or len(data["labs"]) != 2:
        raise ValueError("wrong station banks")
    period, n = payload["period"], payload["shots"]
    if period != 84 or n != 2**18 or len(payload["word"]) != period:
        raise ValueError("invalid word or shot count")
    roots = [cmath.exp(2j * math.pi * k / period) for k in range(period)]
    r = math.sqrt(2 * math.log(2 * (2 * 4 * 4 * (period + 1) * 2 * 2) / 0.01) / n)
    threshold = math.sqrt(2) * r
    amplitude, off_peak, total = 1.0, 0.0, 0
    for station in data["labs"]:
        for port, prep in payload["ports"].items():
            alpha = source_readback(payload, port, prep)
            if abs(sum(abs(z) ** 2 for z in alpha) - 1) > 1e-11:
                raise ValueError("source calibration")
            for arm, freqs in EXPECTED.items():
                banks = station[port][arm]
                if len(banks) != period + 1:
                    raise ValueError("missing intra-word event")
                for labels, freq in zip(((2,), (0, 1)), freqs, strict=True):
                    z = [
                        complex(signed(pair[0], labels, n), signed(pair[1], labels, n))
                        for pair in banks
                    ]
                    coherence = (
                        2
                        * alpha[2].conjugate()
                        * alpha[0]
                        * sum(abs(alpha[j]) ** 2 for j in labels)
                    )
                    for k, value in enumerate(z):
                        actual = value - coherence * roots[(-k * freq) % period]
                        if max(abs(actual.real), abs(actual.imag)) > r:
                            raise ValueError(
                                "terminal quadrature contradicts the calibrated phase law"
                            )
                    spectrum = [
                        abs(
                            sum(z[k] * roots[(k * m) % period] for k in range(period))
                            / period
                        )
                        for m in range(period)
                    ]
                    best = max(range(period), key=spectrum.__getitem__)
                    other = max(x for i, x in enumerate(spectrum) if i != best)
                    if best != freq or spectrum[best] - other <= 2 * threshold:
                        raise ValueError("wrong or unresolved intra-word harmonic")
                    amplitude = min(amplitude, spectrum[best])
                    off_peak = max(off_peak, other)
                    total += 1
    return {
        "resolved_joint_hands": total,
        "weakest_measured_harmonic": round(amplitude, 9),
        "largest_competing_harmonic": round(off_peak, 9),
        "joint_99_modulus_radius": round(threshold, 9),
        "native_pair_and_84_fold": [0, 0],
        "single_warm": [1, 1],
        "one_pair": [0, 1],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=HERE / "COUNTS.json.gz")
    args = p.parse_args()
    print(
        json.dumps(
            check(
                json.loads((HERE / "INPUTS.json").read_bytes()),
                args.counts.read_bytes(),
            ),
            indent=2,
        )
    )
