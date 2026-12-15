"""Source predictions and counterexamples for one local angular derivative.

The scalar preparations and area units are conditional. No ray observation is
filled in from a metric or from the entropy.
"""

from hashlib import sha256
from math import sqrt
from pathlib import Path
import json

from . import shell_readout as shell

OUT = Path(__file__).with_suffix(".json")
RADII = (1 / 4, 3 / 8, 1 / 2)
ALPHAS = (3, 15)


def match(r):
    """Unit de Sitter reference."""
    return (1 - r * r) / (r * r)


def read(r, l1, l2, pair=ALPHAS):
    """Two slopes at one crossing, without assuming the blank."""
    a, b = pair
    if a == b:
        raise ValueError("need distinct calibrations")
    t = (l2 - l1) / (b - a)
    f = a * t - l1
    if f <= 0:
        raise ValueError("no positive areal coefficient")
    return f, r * f * t


def minimum(r, a, angle, ref):
    """A finite lower bound, using a slope and the blank D."""
    if min(a, r) <= 0:
        raise ValueError("positive radius and calibration required")
    return -r * angle * angle / (4 * a) - ref


def slope(r, a, m, d):
    """Linear angular response on a de Sitter blank. Diagnostic controls only."""
    return (a * d + (1 - a / match(r)) * m) / (r * sqrt(1 - r * r))


def infer(r, l1, l2, pair=ALPHAS):
    """Return m and D from measured drive derivatives at two pitches."""
    a, b = pair
    if a == b:
        raise ValueError("need distinct calibrations")
    scale = r * sqrt(1 - r * r)
    m = scale * (b * l1 - a * l2) / (b - a)
    return m, scale * (l2 - l1) / (b - a) + m / match(r)


def targets(p):
    rims = p["shells"][-1]
    assert tuple(rims["radii"]) == (RADII[0], RADII[-1])
    e = rims["energy_from_clock"]
    t = e / 4
    return dict(
        width=p["width"],
        entropy_pair_E=e,
        stress_E=p["energy_from_stress"],
        targets=[
            dict(
                radius=r,
                alpha=match(r),
                blank=-2 * sqrt(1 - r * r),
                eta_times_bearing_slope=t * sqrt(1 - r * r) / r**3,
                eta_times_inward=t / r**2,
                eta_times_slope_at_fixed_pitches=[slope(r, a, t, t) for a in ALPHAS],
            )
            for r in RADII
        ],
    )


def report():
    raw = json.loads(shell.OUT.read_bytes())
    assert raw["source_sha256"] == sha256(shell.p.OUT.read_bytes()).hexdigest()
    controls = []
    for r in RADII:
        for name, m, d in (
            ("static_exterior", 1, 1),
            ("area_only", 1, 0),
            ("release_only", 0, 1),
            ("reversed", 1, -1),
        ):
            pair = [slope(r, a, m, d) for a in ALPHAS]
            got = slope(r, match(r), m, d)
            controls.append(
                dict(
                    case=name,
                    radius=r,
                    matched=got,
                    pair=pair,
                    inferred=infer(r, *pair),
                    single_release=r**3 * got / sqrt(1 - r * r),
                )
            )
    return dict(
        scope="Conditional scalar pulse targets and artificial geometry controls. No observed common ray or coupling.",
        source_sha256=sha256(shell.OUT.read_bytes()).hexdigest(),
        pitch_order=ALPHAS,
        pulses=[targets(p) for p in raw["predictions"]],
        controls=controls,
        measured_bearing_slopes=None,
        calibrated_eta=None,
        measured_mass=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
