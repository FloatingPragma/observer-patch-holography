#!/usr/bin/env python3
"""Verify the single-epoch spectral remap result with two light flights.

All time coordinates in the numerical control are local proper time in the
given geometry (scaled by the original observer's H0). The Level 202 law is
not being run or used to derive a spectrum-to-clock remap.
"""
from argparse import ArgumentParser
import json
from math import sqrt
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq

OM = 0.3153  # External fiducial matter fraction, not a native result.
FIT_B = 0.98579  # Retrospective BAO+CMB phenomenology, not native.
LEVEL202_H0 = 66.79120221169119  # Fixed flat-vacuum comparison, km/s/Mpc.
C_CM_S = 29979245800
MPC_KM = 3.0856775814913673e19
JULIAN_YEAR = 31557600


def hubble(z):
    return sqrt(OM * (1 + z)**3 + 1 - OM)


def drifts(s, f, df):
    z, dz = f(s), df(s)
    actual = (1 + z - hubble(z)) / dz
    ordinary = (1 + s) / df(0) - hubble(z) / dz
    return actual, ordinary


def finite_drift(received_at_present, rate, to_reported_redshift, step=1.e-4):
    """Receiver waits locally and reobserves the same comoving source."""
    def distance(a_e, a_o):
        return quad(lambda a: 1 / (a*a*rate(a)), a_e, a_o,
                    epsabs=2e-13, epsrel=2e-13)[0]

    distance0 = distance(1 / (1 + received_at_present), 1)
    arrivals = []
    for dt in (-step, step):
        a_o = brentq(lambda a: quad(lambda x: 1 / (x*rate(x)), 1, a)[0] - dt,
                     .99, 1.01, xtol=5e-15)
        a_e = brentq(lambda a: distance(a, a_o) - distance0,
                     .1, a_o, xtol=5e-15)
        arrivals.append(to_reported_redshift(a_o/a_e - 1))
    return (arrivals[1] - arrivals[0]) / (2*step)


def report():
    results = {}
    for name,b in (("ordinary",1.), ("retrospective_power",FIT_B), ("curved_remap_control",FIT_B)):
        if name == "curved_remap_control":
            f = lambda s: b*s + .04*s*s
            df = lambda s: b + .08*s
            inverse = lambda z: 2*z / (b + sqrt(b*b + .16*z))
        else:
            f = lambda s: (1+s)**b - 1
            df = lambda s: b*(1+s)**(b-1)
            inverse = lambda z: (1+z)**(1/b) - 1
        results[name] = []
        for s in (.295, .934, 1., 2.33, 4.):
            z = f(s)
            # Two geometries match the transverse distances at this epoch.
            radial = lambda s_: df(s_) / hubble(f(s_))
            transverse = quad(radial, 0, s)[0]
            assert abs(transverse - quad(lambda z_: 1/hubble(z_), 0, z)[0]) < 5e-13
            observed, ordinary = drifts(s,f,df)
            native_repeat = finite_drift(z, lambda a: hubble(1/a-1), inverse)
            ordinary_repeat = finite_drift(s, lambda a: 1/radial(1/a-1), lambda z_: z_)
            assert abs(observed-native_repeat) < 2e-7
            assert abs(ordinary-ordinary_repeat) < 2e-7
            if name == "curved_remap_control":
                assert abs(observed-ordinary) > .001
            else:
                assert abs(observed-ordinary) < 1e-14
            results[name].append({
                "spectral_s": s, "metric_z_assigned": z,
                "transverse_distance_in_c_over_H0": transverse,
                "radial_distance_in_c_over_H0": radial(s),
                "reported_drift_per_H0": observed, "ordinary_inferred_drift_per_H0": ordinary,
                "difference_per_H0": observed-ordinary,
                "two_flight_numeric_residuals_per_H0": [native_repeat-observed, ordinary_repeat-ordinary],
                "Q_independent_duration_over_spectral": (1+z)/(1+s),
                "received_days_for_10_source_days": 10*(1+z),
            })
    standard_forecast = []
    for s in (.5, 1., 2.33, 4.):
        # Velocity equivalent, for example to register spectral coverage and
        # observation precision. Geometry and transfer identical here except H0.
        factor = 10 * JULIAN_YEAR / MPC_KM * C_CM_S * (1 - hubble(s)/(1+s))
        standard_forecast.append({"spectral_s": s,
           "oph_fixed_flat_vacuum_cm_per_s_after_10_years": LEVEL202_H0*factor,
           "planck_fixed_flat_cm_per_s_after_10_years": 67.4*factor})
    return {"scope": "One receiver epoch and first proper-time derivatives only. Ordinary flat comparator can use arbitrary positive H_eff; not a fit of flat LambdaCDM. No native or observed redshift drift. The nonlinear remap is a synthetic control; the power exponent was fit retrospectively under borrowed transfer.",
            "inputs":{"external_matter_fraction": OM, "retrospective_exponent": FIT_B},
            "remap_controls": results, "standard_clock_forecast": standard_forecast}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(report(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")
