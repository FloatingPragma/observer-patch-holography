"""Reobserve a comoving source with one receiver clock in the two distance-matched geometries."""

import argparse
import json
from pathlib import Path

import mpmath as mp

from ...receipts import matches
from .drift_control import C_CM_S, FIT_B, JULIAN_YEAR, MPC_KM, OM


OUT = Path(__file__).with_name("repeat-epoch.json")
H0 = "66.79120221169119"  # the fixed Level 202 + external matter branch in drift_control


def received(scale_time, spectral_s, exponent, matter, effective=False):
    """Solve elapsed receiver time and a fixed radial light range independently in each geometry.

    scale_time is in the first geometry's present Hubble time in both arms.
    The scale factor of each observer is one at the reference reception.
    """
    initial = 1 / (1 + spectral_s) if effective else (1 + spectral_s)**(-exponent)

    def rate(a):
        if effective:
            return a**(exponent-1) * mp.sqrt(matter*a**(-3*exponent) + 1-matter) / exponent
        return mp.sqrt(matter/a**3 + 1-matter)

    def proper(a):
        return 1/(a*rate(a))

    def null(a):
        return 1/(a*a*rate(a))

    # Each source keeps its own comoving range following the first observation.
    # Subtracting the initial flight leaves two short light-path integrals.
    receiver = mp.findroot(lambda x: mp.quad(proper, [1, x])-scale_time,
                           1 + scale_time*rate(1))
    added_range = mp.quad(null, [1, receiver])
    emitted = mp.findroot(lambda x: mp.quad(null, [initial, x])-added_range,
                          initial + added_range/null(initial))
    ratio = receiver/emitted
    return ratio-1 if effective else ratio**(1/exponent)-1


def report():
    with mp.workdps(40):
        exponent = mp.mpf(str(FIT_B))
        matter = mp.mpf(str(OM))
        ten_years = mp.mpf(H0)*10*JULIAN_YEAR/mp.mpf(str(MPC_KM))
        panels = []
        for s in map(mp.mpf, ("0.295", "0.934", "1", "2.33", "4")):
            z = (1+s)**exponent - 1
            rate = mp.sqrt(matter*(1+z)**3 + 1-matter)
            drift = ((1+z)-rate)/ (exponent*(1+s)**(exponent-1))
            second = (1/exponent-1)*drift
            # Retain this difference before converting to ordinary float.
            remapped = received(ten_years, s, exponent, matter)
            ordinary = received(ten_years, s, exponent, matter, effective=True)
            measured = (remapped-ordinary)*C_CM_S/(1+s)
            predicted = second*ten_years**2*C_CM_S/(2*(1+s))
            if abs(measured-predicted) > abs(predicted)*mp.mpf("1e-6"):
                raise ValueError("The two full flights disagree with the second-derivative prediction")
            panels.append({"spectral_redshift": float(s), "first_drift_per_H0": round(float(drift), 10),
                           "second_drift_difference_per_H0_squared": round(float(second), 11),
                           "ten_year_velocity_difference_cm_s": float(mp.nstr(measured, 8)),
                           "second_order_forecast_cm_s": float(mp.nstr(predicted, 8))})
        clock_rate = (1/exponent - 1)*ten_years
        return {"origin_scale_factor": 1, "proper_time_unit_H0_km_s_Mpc": H0,
                "external_matter_fraction": OM, "retrospective_power": FIT_B,
                "ten_year_clock_quadratic_offset_ms": round(float(clock_rate*10*JULIAN_YEAR*500), 8),
                "ten_year_clock_first_order_fractional_rate_shift": float(mp.nstr(clock_rate, 8)),
                "panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("Different repeated-epoch flights")
        print("Verified the same-clock repeat flights and the second-order drift contrast.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
