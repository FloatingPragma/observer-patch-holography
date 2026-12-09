"""Independent proper-distance integration of the dust rods and held threshold."""
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
DUST = HERE.parents[3] / "interval_echo_published_records" / "spherical_dust"


def solve(rate, ell):
    # Integrate spacelike geodesics directly in the comoving clock's proper time t.
    # Variables: t, dt/ds, comoving coordinate, volume divided by 4 pi.
    def field(_, v):
        t, dt, x, _ = v
        q = 1 - 1.5*rate*t
        a = q**(2/3)
        return [dt, rate*(1+dt**2)/q, (1+dt**2)**0.5/a, (a*x)**2]

    def reaches_volume(_, v):
        return v[3] - ell**3/3

    reaches_volume.terminal = True
    result = solve_ivp(field, (0, 2*ell), [0]*4, method="DOP853", rtol=3e-14,
                       atol=1e-17, max_step=ell/32, events=reaches_volume)
    if not result.success or len(result.y_events[0]) != 1:
        raise ValueError("Volume was not reached")
    t, _, x, _ = result.y_events[0][0]
    return (((1 - 1.5*rate*t)**(2/3)*x/ell)**2 - 1)/ell**2


def main():
    clocks = json.loads((DUST / "null_beam.json").read_bytes())["stocks"]
    rows = json.loads((HERE / "result.json").read_bytes())["arms"]
    for name, row in rows.items():
        raw = clocks[name]["128"]["acquisition"]
        tick = Fraction(raw["clock_unit"])
        # Independent extraction from marks at -1/4, +1/4: the even part has only the h term.
        h = -16*(raw["clock_calibration"][0]+raw["clock_calibration"][2])*tick
        measured = solve(float(h), 1/8)
        lower, upper = row["radii"]["8"]["area_contrast_over_4pi_ell4"]
        if not lower - 2e-11 <= measured <= upper + 2e-11:
            raise ValueError(f"Independent proper-ball survey disagrees on {name}")
        print(name, f"{measured:.10f}")
    # Corrupt a held mark only; that input does not participate in estimating h.
    if __package__:
        from .experiment import collapse_interval
    else:
        from experiment import collapse_interval
    shifted = deepcopy(clocks["held"]["128"]["acquisition"])
    shifted["clock_calibration"][3] += 1000
    try:
        collapse_interval(shifted)
    except ValueError as exc:
        if "Held clock" not in str(exc):
            raise
    else:
        raise ValueError("A corrupted held clock passed the decoder")


if __name__ == "__main__":
    main()
