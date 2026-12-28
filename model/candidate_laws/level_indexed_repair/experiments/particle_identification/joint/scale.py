"""Compare a proposed local tick with an independently inferred cosmological age."""

from fractions import Fraction as F
import json
from math import asinh, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
SECOND_PER_GYR = 365.25 * 86400 * 1e9
C = 299792458
PLANCK_TIME = 5.391247e-44
PLANCK_LENGTH = 1.616255e-35
CELL = 1.6309682414
H = 6.62607015e-34
EV = 1.602176634e-19
ELECTRON_EV = 510998.95069


def shifts(period_per_tick):
    return H / (ELECTRON_EV * EV) / period_per_tick


def main():
    receipt = ROOT / "code/cosmology/level202_screen/runtime/sky_fitted_screen.json"
    background = json.loads(receipt.read_bytes())["background_of_202_fit"]
    fitted = background["camb"]
    age = fitted["age_Gyr"]
    matter = fitted["matter_share"]
    # Compute the physical scale from the area, without a receipt count.
    radius = sqrt(20 * 4**202 * CELL / (4 * pi)) * PLANCK_LENGTH
    horizon_time = radius / C / SECOND_PER_GYR
    dust = 2 * horizon_time / 3 * asinh(sqrt((1 - matter) / matter))
    assert abs(horizon_time - 17.692) < 0.0001
    assert abs(dust - background["dust_and_vacuum"]["age_Gyr"]) < 0.0001
    assert round(age, 3) == 13.810 and round(dust, 3) == 13.816
    print(
        f"Horizon time {horizon_time:.4f} Gyr. Dust plus vacuum {dust:.4f} Gyr. Sky fit {age:.4f} Gyr."
    )
    # The local comparison survives a change of clock units at either end.
    pulse = (
        Path(__file__).resolve().parents[2]
        / "cut_variance/entropy_volume/clock_decision/pulse-intervals.json"
    )
    records = json.loads(pulse.read_bytes())
    for opening in ("1500", "1501"):
        arms = records[opening]["arms"]
        assert len(arms) == 8
        for placement, row in arms.items():
            x, y, z = row["paidTrain"][6:9]
            assert y[0] == x[0] + 1 == z[0] - 1
            assert y[1] - x[1] == z[1] - y[1] == y[2] - x[2] == 3
            assert z[2] - y[2] == (1 if (opening, placement) == ("1500", "11") else 3)
    print("Matched payments at 45 and 66: one 3,1 reception and fifteen 3,3 controls.")
    # Count equivalent periods, without asserting an observer lived through them.
    for multiple in (1, 2):
        tick = multiple * PLANCK_TIME
        duration = age * SECOND_PER_GYR / tick
        at_right_angle = shifts(tick)
        print(
            f"Tick = {multiple} t_P, age equivalent {duration:.7g} ticks, right-angle period shift {at_right_angle:.7g} ticks."
        )
        assert abs(duration * tick / SECOND_PER_GYR - age) < 1e-12
    assert shifts(2 * PLANCK_TIME) == shifts(PLANCK_TIME) / 2
    # Exact dimensionless kinematic controls, taking the incident energy
    # equal to the proposed mass energy. These are predictions only.
    for cosine, wanted in ((1, F(1)), (0, F(1, 2)), (-1, F(1, 3))):
        ratio = F(1, 2 - cosine)
        assert ratio == wanted
        assert (1 + (1 - ratio)) ** 2 == 1 + (1 + ratio**2 - 2 * ratio * cosine)
        assert 1 / ratio - 1 == 1 - cosine


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
