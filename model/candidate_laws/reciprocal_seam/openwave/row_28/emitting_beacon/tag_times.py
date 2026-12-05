"""Exact finite interval check for matched emission and reception timestamps.

The receipt evaluates analytic controls, not claimed native proper clocks.
Inputs are independently bounded proper durations in a common unit, with
equal emitter spacing established independently of the received records.
"""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRID = 10**13


def require(ok, message):
    if not ok:
        raise ValueError(message)


def outward(lo, hi, n=GRID):
    return F((lo*n).__floor__(), n), F((hi*n).__ceil__(), n)


def exp_point(x):
    """Outward rational enclosure, computed without floating exp or log."""
    if x < 0:
        lo, hi = exp_point(-x)
        return outward(1/hi, 1/lo)
    require(x <= 8, "Outside the declared exponential certification range")
    s = t = F(1)
    for k in range(1, 41):
        t = t*x/k
        s += t
    return outward(s, s + t*x/(41*(1-x/42)))


def log_point(x):
    if x < 1:
        lo, hi = log_point(1/x)
        return -hi, -lo
    require(1 <= x <= 128, "Outside the declared logarithm certification range")
    z = (x-1)/(x+1)
    z2 = z*z
    s, p = F(0), z
    for k in range(700):
        s += 2*p/(2*k+1)
        p *= z2
        if p < F(1, 10**17):
            return outward(s,s+2*p/((2*k+3)*(1-z2)))
    raise ValueError("Logarithm tail did not converge inside certificate budget")


def scaled(low, high, n):
    require(0 <= low[0] <= low[1] and 0 <= high[0] <= high[1], "Require positive factors")
    return outward(low[0]*high[0],low[1]*high[1],n)


def interval_product(a,b):
    return scaled(a,b,GRID)


def negexp(x):
    return exp_point(-x[1])[0], exp_point(-x[0])[1]


def sub(a,b):
    return a[0]-b[1], a[1]-b[0]


def log_enclosure(p):
    return log_point(p[0])[0], log_point(p[1])[1]


def equation(h, e, a, b):
    # For every positive H the sign equals the sign of
    # integral_0^(a-e) exp(Hx) dx - integral_e^b exp(-Hx) dx.
    x,y = sub(a,e)
    u,v = exp_point(h*x)[0], exp_point(h*y)[1]
    p,q = negexp((h*e[0],h*e[1]))
    r,s = negexp((h*b[0],h*b[1]))
    return u-1-q+r, v-1-p+s


def fit_positive(e, a, b):
    """Enclose every positive H compatible with three shared tags."""
    require(0 < e[0] <= e[1] and 0 < a[0] <= a[1] and 0 < b[0] <= b[1],
            "Need positive measured clock intervals")
    if not (e[1] < a[0] and a[1] < b[0]):
        return None  # No resolved strict drift of already stretched gaps.
    start, stop = F(1,4), F(2)
    require(equation(start,e,a,b)[1] < 0 < equation(stop,e,a,b)[0],
            "For this receipt a wider positive H search window is needed")
    lower_lo,lower_hi = start,stop
    upper_lo,upper_hi = start,stop
    for _ in range(17):
        m = (lower_lo + lower_hi)/2
        if equation(m,e,a,b)[1] < 0:
            lower_lo = m
        else:
            lower_hi = m
        n = (upper_lo + upper_hi)/2
        if equation(n,e,a,b)[0] > 0:
            upper_hi = n
        else:
            upper_lo = n
    return outward(lower_lo,upper_hi,n=10**6)


def forecast(e, a, h):
    p, q=negexp(interval_product(h,e))
    x, y=negexp(interval_product(h,a))
    # y3 is the normalized inverse-exponential receiver reading, not
    # another mark used to fit the model.
    z0,z1 = outward(1-(1-x)*(1+q+q*q),1-(1-y)*(1+p+p*p))
    require(0 < z0 <= z1 < 1, "Fourth mark not independently guaranteed to reach the receiver")
    log0, log1 = log_enclosure((z0,z1))
    return outward(-log1/h[1], -log0/h[0], n=10**6)


def booked_interval(parts):
    # Exact rounded instrument bin plus one reserve bin. All reference
    # durations here are logs of explicitly stated positive rationals.
    low, high = log_point(parts)
    pad = F(1, 100000)
    return outward(low-pad,high+pad,n=100000)


def report():
    # H=1 in reference inverse-duration units, q=1/2,
    # normalized received coordinates (1, 7/15, 1/5, 1/15).
    y = [F(1),F(7,15),F(1,5),F(1,15)]
    e, a, b = map(booked_interval,(F(2),1/y[1],y[1]/y[2]))
    held = booked_interval(1/y[3])
    h = fit_positive(e,a,b)
    require(h is not None and h[0] < 1 < h[1], "Rate control not recovered")
    predicted = forecast(e,a,h)
    require(predicted[0] <= held[0] <= held[1] <= predicted[1], "Held reference not enclosed")

    # A constant-rate receiver never passes this test for positive drift.
    require(fit_positive(e,a,a) is None, "Stationary-rate control invented expansion")
    # A detector can keep a steady schedule and still stamp a held mark
    # late by a known large amount. Keep that stamp out of the fit.
    waited = (held[0]+F(1,10), held[1]+F(1,10))
    require(waited[0] > predicted[1], "Held delayed-report control not resolved")
    # Radial Minkowski source spoof: mean value at each interval gives
    # exp(rapidity) = its receive-to-send period ratio at some interior
    # source event. Those events are at most 2 e apart on the source clock.
    # Thus this lower bound on max proper acceleration / c needs no
    # instantaneous carrier sample or phase derivative.
    spoof_floor = log_point(b[0]/a[1])[0] / (2*e[1])
    require(spoof_floor > 0, "No resolved radial acceleration control")
    encode = lambda x: [str(v) for v in x]
    return {"scope":"Analytic constant-H flat vacuum and delayed-report controls; neither is a native proper-clock result.",
            "clock_duration_unit":"arbitrary independently common reference unit",
            "emission_period":encode(e),"first_two_reception_gaps":[encode(a),encode(b)],
            "identified_H_from_first_three_named_marks":encode(h),
            "predicted_fourth_reception_relative_to_first":encode(predicted),
            "held_fourth_interval":encode(held),
            "held_read_rejected_if_replaced_with_delayed_report":encode(waited),
            "stationary_reception_pattern_resolves_positive_H":False,
            "minimum_radial_flat_spoof_max_source_proper_acceleration_over_c":str(outward(spoof_floor,spoof_floor,n=10**6)[0]),
            "analytic_normalized_receiver_coordinates":list(map(str,y))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    args = p.parse_args()
    result = json.dumps(report(),indent=2)+"\n"
    if args.verify:
        require(result == (HERE/"tag-times.json").read_text(),"Changed tagged timestamp receipt")
        print("Verified finite tagged timing inversion and held fourth reception")
    else:
        print(result,end="")


if __name__ == "__main__":
    main()
