"""Can an early *binary return* on the signed launch see a shift of the sharp front?"""

import json
from hashlib import sha256
from math import atanh, sin, sqrt
from pathlib import Path
from scipy.integrate import quad

from . import early_weight as weight
from . import one_threshold as gate

OUT = Path(__file__).with_suffix(".json")
RIMS = (gate.U, gate.V)
MID = gate.W
IMPACTS = (1 / 8, 1 / 32, 1 / 128, 1 / 512, 1 / 2048)
WIDTHS = gate.source.p.WIDTHS


def _integrals(r, impact):
    """Slopes per unit T at independently anchored radii in a stationary shell."""
    if r not in RIMS or not 0 <= impact <= 1 / 8:
        raise ValueError("fixed inner or outer rim, direct branch only")

    def integral(f):
        return quad(f, *sorted((MID, r)), epsabs=1e-13, epsrel=1e-13)[0]

    def c(y):
        return sqrt(1 - impact**2 * (1 - y * y) / y**2)

    def optics(y):
        return (c(y) * gate.cost(y) + (gate.cost(y) - gate.cost(MID)) / c(y)) / (
            1 - y * y
        )

    # Rationalize 1/c-1 before integrating. The radial intercept is independent.
    slack = impact**2 * integral(lambda y: 1 / (y * y * c(y) * (1 + c(y))))
    radial = abs(atanh(r) - atanh(MID))
    a = integral(lambda y: 1 / (y * y * c(y)))
    theta = impact * a
    shifted = integral(optics)
    prob = sin(theta / 2) ** 2
    slope = -shifted * (sin(theta) / impact if impact else a) / 2
    return dict(
        radius=r,
        impact=impact,
        half_deadline=radial + slack,
        half_slack=slack,
        angle=theta,
        blank_yes=prob,
        half_range_derivative=shifted,
        yes_derivative=slope,
    )


def response(r, impact):
    if impact <= 0:
        raise ValueError("differentiate at positive slack")
    return _integrals(r, impact)


def front(r):
    row = _integrals(r, 0)
    return dict(
        radius=r,
        half_radial_time=row["half_deadline"],
        radial_time_slope=row["half_range_derivative"],
        limit_of_deadline_slopes_from_above=row["yes_derivative"],
        right_slope_on_exact_radial_deadline=0,
    )


def copy_floor(p, loss, b):
    """Any fixed yes/no protocol, independent signs across copies. Not a shot error."""
    a = loss / b
    # For x=number of copies times p, x+sqrt(2x(1-p)) must reach a.
    h = sqrt((1 - p) / 2)
    return (a / (sqrt(h * h + a) + h)) ** 2 / p


def costs(row, width, b):
    """η times the required sensitivity. The lower limits use a known blank p."""
    p = row["blank_yes"]
    energy = gate.source.p.energy(width)[0] / 2
    loss = -row["yes_derivative"] * energy / 4
    return dict(
        width=width,
        eta_times_required_drop=loss,
        minimum_eta=loss / (b * (p + sqrt(2 * p * (1 - p)))),
        copies_lower_bound_at_unit_test_gain=copy_floor(p, loss, b),
        minimum_eta_if_packet_count_preserved=loss / (b * p),
    )


def report():
    b = weight.limiting_norm()
    rows = []
    for r in RIMS:
        for impact in IMPACTS:
            case = response(r, impact)
            rows.append(dict(**case, requirements=[costs(case, w, b) for w in WIDTHS]))
    return dict(
        scope="Necessary condition for a fixed all-attempt effect on a single signed preparation. Synthetic sharp geometry.",
        pilot_sha256=sha256(weight.s.OUT.read_bytes()).hexdigest(),
        norm_squared=b,
        middle=MID,
        fronts=[front(r) for r in RIMS],
        settings=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
