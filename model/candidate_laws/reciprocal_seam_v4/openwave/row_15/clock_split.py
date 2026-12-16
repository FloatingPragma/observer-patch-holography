"""What additive end-clock responses survive a linear electric contribution?"""

import cmath
from hashlib import sha256
import json
from itertools import product
from math import asin, sqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
HELD = OUT.with_name("nine_meter.json")
SIGNS = OUT.parent.parent / "row_23/scale_probe.json"
PATH = OUT.parent.parent / "row_13/front_gap.json"
Q = (-3, 1, 0)  # lower, colour, vacancy vs upper, in thirds


def signs(angle):
    """Two sign checks with both outcomes kept. The analyser precedes the last sign."""
    x = cmath.exp(-1j * angle)
    return [
        abs(1 + a * b * probe * x) ** 2 / 8
        for probe in (1, -1j)
        for b in (1, -1)
        for a in (1, -1)
    ]


def decode(rows):
    def single(out, q):
        settings = product((1, 1j), (1, -1), (1, -1))
        z = sum(
            a * b * probe * p for (probe, b, a), p in zip(settings, out, strict=True)
        )
        assert abs(abs(z) - 1) < 1e-10
        return -cmath.phase(z * cmath.exp(1j * q * q / 27))

    lower, c, v = [single(row, q) for row, q in zip(rows, Q, strict=True)]
    u = -v
    neutral = lower + 3 * c - 4 * v
    return dict(residuals=[lower, c, v], upper=u, quartet=neutral, N=2 * neutral + u)


def example(lower, c, u, edge):
    # Three sector differences after removing the known electric phase.
    d = [x - u - edge * q / 3 for x, q in zip((lower, c, 0), Q, strict=True)]
    return dict(
        rates=[signs(q * q / 27 + r) for q, r in zip(Q, d, strict=True)],
        L_C_U_edge=[lower, c, u, edge],
        N=2 * lower + 6 * c + u,
        P=lower + 6 * c + 2 * u,
    )


def report():
    held, sign, path = [json.loads(p.read_bytes()) for p in (HELD, SIGNS, PATH)]
    assert held["manifest"] == sign["manifest"] == path["manifest"]
    assert held["holders"] == sign["holders"] == path["holders"][-10:]
    assert sha256(HELD.read_bytes()).hexdigest() == sign["nine_meter_sha256"]
    assert sign["companions"] == ["lower", "colour"] and sign["stops"][1] == 1
    parked = {}
    for key in ("base", "charge", "quadratic"):
        pair = [x / sign["unit"] for x in sign["trials"][key]["parked"][1]]
        parked[key] = decode([pair[:8], pair[8:], signs(0)])
    rivals = [example(0.040, 0.012, 0.003, 0.009), example(0.001, 0.025, 0.003, 0.048)]
    inferred = decode(rivals[0]["rates"])
    A, U = inferred["quartet"], inferred["upper"]
    inferred["P_if_positive"] = [A + 2 * U, 2 * A + 2 * U]
    a, b, c, d = held["ports"]["terminal_L"][0]
    z = (a - b + 1j * (d - c)) / (2 * held["unit"])
    shifted = z * cmath.exp(-1j * inferred["residuals"][0])
    e = asin(4 * sqrt(2) * 1e-6)
    chi = max(1 / 108 - 0.009259239, 0.009259280 - 1 / 108)
    return dict(
        manifest=held["manifest"],
        reference=path["holders"][-11],
        endpoints=held["holders"][-2:],
        vacancy_prediction=signs(0),
        parked=parked,
        synthetic=rivals,
        synthetic_inverse=inferred,
        synthetic_L_plus_i_change=(z - shifted).imag,
        error_N=17 * e + 96 * chi,
        error_P_upper=18 * e + 96 * chi,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
