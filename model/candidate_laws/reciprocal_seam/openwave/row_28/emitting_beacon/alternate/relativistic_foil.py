"""Stable-source flat-space countermodel for the four-epoch beacon."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
OUT = HERE / "kinematic-foil.json"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def as_decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def simple(x):
    return format(x.quantize(Decimal("0.000000000000001")), "f")


def simpson(f, a, b, panels=128):
    h = (b - a) / panels
    return h/3 * (f(a) + f(b) +
                  sum((4 if i % 2 else 2)*f(a+i*h) for i in range(1, panels)))


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def neg(a):
    return -a[1],-a[0]


def mul(a,b):
    xs = [x*y for x in a for y in b]
    return min(xs),max(xs)


def div(a,b):
    require(not (b[0] <= 0 <= b[1]), "Interval denominator might vanish")
    return mul(a,(1/b[1],1/b[0]))


def exact(x):
    return Q(x),Q(x)


def log_enclosure(x, count=16):
    require(x >= 1, "Log enclosure needs x at least one")
    r = (x-1)/(x+1)
    lower = 2*sum(r**(2*i+1)/Q(2*i+1) for i in range(count))
    return lower, lower+2*r**(2*count+1)/((2*count+1)*(1-r*r))


def det(a):
    out = exact(0)
    for p in permutations(range(3)):
        term = mul(mul(a[0][p[0]],a[1][p[1]]),a[2][p[2]])
        inversions = sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        out = add(out,neg(term) if inversions%2 else term)
    return out


def round_out(bounds,digits=8):
    m = 10**digits
    x,y = (v*m for v in bounds)
    return [str(Q(x.numerator//x.denominator,m)),str(-Q((-y.numerator)//y.denominator,m))]


def flat_gamma_interval(paired_stamps):
    """Three progression marks, after first emission/reception origins.

    Supply ordered intervals in receiver then emitter proper time. Both
    are independently in the same clock units. This is a necessary
    inertial-flat condition. A positive result alone is not sufficient.
    """
    require(len(paired_stamps)==3, "The conic requires three nonzero mark pairs")
    rows, target = [], []
    for dv,ds in paired_stamps:
        require(0 < dv[0] <= dv[1] and 0 < ds[0] <= ds[1],
                "Unresolved clock stamps measured from the first mark")
        rows.append([exact(1),div(exact(1),ds),div(exact(1),dv)])
        target.append(mul(exact(Q(1,2)),add(div(dv,ds),div(ds,dv))))
    det1 = det(rows)
    det2 = det([[b,a[1],a[2]] for a,b in zip(rows,target,strict=True)])
    return div(det2,det1),det1


def flat_straight_motion_test(gs, factor, e):
    # Each proper-clock difference from first mark is separately bounded,
    # including any uncertainty in locating that reference mark. The
    # four-mark conic allows arbitrary fixed transverse velocity.
    marks = []
    h = log_enclosure(factor)
    for i,g in enumerate(gs[1:],1):
        nominal_v = exact(i)
        nominal_s = add(nominal_v,neg(div(log_enclosure(g/gs[0]),h)))
        marks.append((add(nominal_v,(-e,e)),add(nominal_s,(-e,e))))
    gamma,det1 = flat_gamma_interval(marks)
    require(0 < gamma[0] < gamma[1] < 1, "Clock errors do not exclude all straight inertial flat paths")
    return {
        "each_proper_stamp_error_from_first_mark":str(e),
        "unknown_conic_parameter_gamma_enclosure":round_out(gamma),
        "determinant_enclosure":round_out(det1),
        "all_flat_two_inertial_worldline_paths_excluded":True,
        "scope":"Proper clock stamps, an inertial central reference and direct signals. Allows transverse emitter motion.",
    }


def straight_positive_control():
    # Flat transverse motion from x=1,y=0 relative to the central receiver.
    # (y,r) are rational points on r*r-y*y=1. The central first reception
    # occurs at v=0 for a source emitting at coordinate t=-1.
    gamma,p = Q(5,4),Q(3,4)
    marks = []
    for m in (2,3,4):
        y,r = Q(m*m-1,2*m),Q(m*m+1,2*m)
        s = y/p
        v = gamma*s - 1 + r
        require(r*r-y*y==1 and gamma**2-p**2==1, "Noninertial positive control")
        marks.append((v,s))
    recovery,_ = flat_gamma_interval([(exact(v),exact(s)) for v,s in marks])
    require(recovery==exact(gamma), "Conic rejects valid transverse velocity")
    return {"receiver_then_source_clock_pairs":[["0","0"]]+[[str(v),str(s)]for v,s in marks],
            "exact_recovered_inertial_factor":str(gamma)}


def report():
    factor, first_z, source_period = Q(11,10), Q(1,10), Q(2,3)
    gs = [1 + first_z * factor**n for n in range(4)]
    inverse = [source_period*g for g in gs]
    same_fit = (inverse[2]-inverse[1]) / (inverse[1]-inverse[0])
    forecast = inverse[2] + same_fit * (inverse[2]-inverse[1])
    require(same_fit == factor and forecast == inverse[3] == Q(3777,5000),
            "Four-epoch control changed")
    horizon_stamp = first_z/(1+first_z)
    before, after = Q(1,5), Q(1,12)
    before_return = (1+first_z)*before-first_z
    after_return = (1+first_z)*after-first_z
    require(after < horizon_stamp < before and before_return == Q(3,25) and after_return < 0,
            "Horizon mark predictions changed")

    # Common received-frequency inversions and source-clock observations
    # are allowed independent simultaneous finite error intervals.
    error = Q(1,10_000)
    blo, ahi = gs[3]-error, gs[2]+error
    s_lo, s_hi = Q(22,25), Q(9,10)
    require(s_lo < 1/gs[3] < 1/gs[2] < s_hi and blo > ahi,
            "Held source interval is not independently enclosed")
    # ln(b/a) >= (b-a)/b for b>=a>0. This lower bound does not fit H.
    delta_rapidity_lower = (blo-ahi)/blo
    avg_abs_accel_lower = delta_rapidity_lower/s_hi
    local_accel_upper = Q(1,100)
    require(avg_abs_accel_lower > local_accel_upper, "Held acceleration fails to discriminate")

    # Illustrative Minkowski coordinates and the exact analytic shared-log
    # formula evaluated at exact clock marks. No floating rate inference.
    with localcontext() as context:
        context.prec = 50
        h = as_decimal(factor).ln()
        a0, g0, u0 = as_decimal(first_z), as_decimal(gs[0]), Decimal(-4)
        def g(v):
            return 1+a0*(h*v).exp()
        def own_time(v):
            return v-(g(v)/g0).ln()/h
        def outgoing_u(v):
            return u0+own_time(v)+(1/g(v)-1/g0)/h
        arms = []
        for i, expected in enumerate(gs):
            v = Decimal(i)
            u, s = outgoing_u(v), own_time(v)
            x, t = (v-u)/2, (v+u)/2
            require(abs(g(v)-as_decimal(expected)) < Decimal("1e-47"), "Wrong radial Doppler target")
            require(abs(t+x-v) < Decimal("1e-47") and x >= 2, "Outgoing position cannot issue this inward mark")
            if i:
                p = Decimal(i-1)
                require(s > own_time(p), "Source clock does not go forward")
                require(abs(s-own_time(p)-simpson(lambda y: 1/g(y),p,v)) < Decimal("1e-12"),
                        "Independent quadrature disagrees with analytic source clock")
                require(abs(u-outgoing_u(p)-simpson(lambda y: 1/g(y)**2,p,v)) < Decimal("1e-12"),
                        "Independent quadrature disagrees with null-coordinate trajectory")
            arms.append({
                "tag": f"M{i}", "receiver_proper_time":i,
                "emitter_proper_time_decimal":simple(s),
                "fixed_carrier_period_on_emitter_clock":str(source_period),
                "inverse_received_frequency":str(inverse[i]),
                "redshift_plus_one":str(expected),
                "flat_inertial_chart_emission_t_decimal":simple(t),
                "flat_inertial_chart_emission_x_decimal":simple(x),
                "flat_source_proper_acceleration_over_c_decimal":simple(h*(g(v)-1)),
            })
        held_elapsed = own_time(Decimal(3))-own_time(Decimal(2))
        require(as_decimal(s_lo) < held_elapsed < as_decimal(s_hi),
                "The independently bounded held emitter clock misses")
    return {
        "scope":"Exact analytic radial exterior descriptions, not native archive or carrier measurements.",
        "common_clock_and_frequency_marks":arms,
        "fit_to_three_receptions":{"growth_factor":str(factor), "held_inverse_frequency":str(forecast)},
        "conditional_last_emission_stamp":{
            "scope": "Constant-H expanding branch continued, not a finite-data event horizon.",
            "exp_minus_H_times_source_time_from_first_mark_at_boundary":str(horizon_stamp),
            "preboundary_source_stamp_in_same_units":str(before),
            "predicted_exp_minus_H_times_receiver_time_from_first_mark":str(before_return),
            "postboundary_source_stamp_in_same_units":str(after),
            "postboundary_mark_cannot_be_received_on_stated_continuation":True,
        },
        "two_clock_inertial_flat_test": flat_straight_motion_test(gs, factor, Q(1,20_000_000)),
        "two_clock_flat_transverse_positive_control":straight_positive_control(),
        "higher_contrast_two_clock_planning_control":{
            "inverse_frequency_difference_growth": "2",
            "first_redshift":"1/4",
            "result": flat_straight_motion_test([1+Q(1,4)*2**n for n in range(4)], Q(2), Q(1,10_000)),
        },
        "separately_calibrated_source_acceleration_control":{
            "held_marks":["M2","M3"], "additive_error_on_each_g":str(error),
            "source_proper_elapsed_enclosure":[str(s_lo),str(s_hi)],
            "rapidity_change_lower":str(delta_rapidity_lower),
            "mean_abs_acceleration_over_c_lower":str(avg_abs_accel_lower),
            "independent_sensor_mean_abs_acceleration_over_c_upper":str(local_accel_upper),
            "entered_upper_excludes_radial_flat_foil":True,
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    receipt = json.dumps(report(), indent=2)+"\n"
    if a.verify:
        require(receipt == OUT.read_text(), "Changed kinematic foil receipt")
        print("Verified the stable-source flat foil and the finite acceleration discriminator")
    else:
        print(receipt, end="")


if __name__ == "__main__":
    main()
