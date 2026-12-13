"""Conditional reconstruction of invariant energy from region records, with null tests."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..row_19 import shared
from ..row_26 import entropy, screening

OUT = Path(__file__).with_suffix(".json")


def energy(a, b, sa, sb):
    """Return pi times energy in units with hbar c = 1."""
    if not 0 < a < b:
        raise ValueError("ordered proper radii required")
    return (b * sb - a * sa) / (b * b - a * a)


def predict(a, b, c, sa, sb):
    """Eliminate both energy and second moment to predict the outer response."""
    if c <= b:
        raise ValueError("third radius must enclose both")
    return (a * sa + (c * c - a * a) * energy(a, b, sa, sb)) / c


def invariant_squared(frame_energy, moving):
    """Frame energy and three pairs of complete-source readings, matched units."""
    if len(moving) != 3 or frame_energy <= 0:
        raise ValueError("one positive energy and three axes required")
    momentum = []
    for plus, minus in moving:
        if plus + minus != F(10, 3) * frame_energy:
            raise ValueError("different total or boost calibration")
        momentum.append(F(3, 8) * (minus - plus))
    square = frame_energy**2 - sum(x**2 for x in momentum)
    if square < 0:
        raise ValueError("spacelike total")
    return square


def weigh(blank, low, high, increment):
    if high == low or increment == 0:
        raise ValueError("unresolved active increment")
    return increment * (low - blank) / (high - low)


def read():
    data = entropy.OUT.read_bytes()
    receipt = json.loads(data)
    raw = screening.OUT.read_bytes()
    source = json.loads(raw)
    assert source["contacts"] == receipt["contacts"]
    p = F(source["each"]["low"][1][0], source["unit"])
    bank = shared.OUT.read_bytes()
    assert sha256(bank).hexdigest() == receipt["shared_sha256"]
    trial = json.loads(bank)
    fractions = [F(row[0], trial["unit"]) for row in trial["each"]["low"]["free"]]
    assert fractions[0] == p and trial["counts"] == [1, 2, 3, 4]
    s = F(receipt["entropy_slope_from_odd"], receipt["unit"])
    outer = predict(1, 2, 3, s, s)
    # Max common absolute error in three response readings before the
    # signed three-radius residual can reach zero.
    slope_error = abs(outer - s) / (
        1 + abs(predict(1, 2, 3, F(1), F(0))) + abs(predict(1, 2, 3, F(0), F(1)))
    )
    return dict(
        entropy_sha256=sha256(data).hexdigest(),
        screening_sha256=sha256(raw).hexdigest(),
        conditional_mark_fraction=str(p),
        first_mark_counts=trial["counts"],
        conditional_low_fractions=list(map(str, fractions)),
        conditional_high_fractions=[str(-v) for v in fractions],
        control="unchanged independent exterior, supplied radius ratios 1:2:3",
        repeated_contact_slope=str(s),
        required_third=str(outer),
        first_possible_common_error=str(slope_error),
        measured_proper_radii=None,
        measured_exterior_increment=None,
        inferred_rest_energy=None,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    answer = read()
    if cli.parse_args().write:
        OUT.write_text(json.dumps(answer, indent=2) + "\n")
    assert answer == json.loads(OUT.read_bytes())
    print(answer)
