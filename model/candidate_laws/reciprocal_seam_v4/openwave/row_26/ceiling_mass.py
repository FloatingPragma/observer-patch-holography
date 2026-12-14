"""Conditional mass bounds from the two-cap entropy inequality, in c = ℏ = 1."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
INPUT = OUT.with_name("two_ceilings.json")
PIN = "d5e965b11cfc7f966d4b571622ac232f1d132ac5bed359970175276604f0b994"
PI_UP = Q(355, 113)


def floors(d, b):
    """b is a supplied positive lower limit on dr/dℓ, except for ER."""
    assert d > 0 and 0 < b <= 1
    return {
        "proper_energy_R": d / (4 * PI_UP),
        "active_mass_R_if_interior_floor": d * b * (1 + b) / (2 * PI_UP),
        "peak_mass_surplus_R_if_both_floors": d * b**3 / PI_UP,
    }


def controls():
    # Synthetic examples, G = R = 1. Integrate U = 1 + sum a_n x^n.
    k = 1 + Q(1, 10**7)
    a = 5 * (k**3 - 1) / 3
    c = 105 * (k**3 - 1) / 8
    radii = {}
    for name, terms in (
        ("positive_density", {2: a}),
        ("signed_density", {2: c, 4: -2 * c, 6: c}),
    ):
        assert 1 + sum(3 * v / (n + 3) for n, v in terms.items()) == k**3
        rim = 1 + sum(terms.values())
        mass = (1 - rim**-2) / 2
        radii[name] = dict(
            U_coefficients={str(n): str(v) for n, v in terms.items()},
            j_at_R=float(mass),
            j_at_2R=float(mass / 4),
        )
    return dict(flat_radius=str(k), controls=radii)


def read():
    raw = INPUT.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    t = json.loads(raw, parse_float=Q)
    d = Q(425, 10**9)
    assert t["variance_millionths"] == 1000
    assert [len(c["faces"]) for c in t["controls"]] == [8, 13]
    assert min(c["guaranteed_nats"] for c in t["controls"]) > d
    b = Q(99, 100)
    return dict(
        two_ceilings_sha256=PIN,
        manifest_sha256=t["source"]["manifest_sha256"],
        entropy_gain_lower_nats=str(d),
        additional_ceiling_allowance="0",
        illustrative_floor=str(b),
        strict_lower_bounds={k: str(v) for k, v in floors(d, b).items()},
        geometry_only=controls(),
        measured_mass=None,
        measured_acceleration=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
