"""An explicit free flight through shifted appointments. No sign fitting."""
import json

from flint import arb, ctx
import numpy as np

from . import charged_flight as cf, seal, shell_flight, winding


B = 10**7
DEN = 240*B+1
TURNS = DEN*winding.fibonacci(300)


def nearest(x):
    return int((x+arb(1)/2).floor().unique_fmpz())


def align(m, step, rho):
    """Increase m by a multiple of step to make rho*m close to an integer."""
    q = winding.fibonacci(151)
    p = winding.fibonacci(153)
    residual = rho*m-nearest(rho*m)
    jump = nearest(-q*residual)*pow(step*p, -1, q) % q
    return m+step*jump


def profile(homes):
    """Compute one radius for a whole resolution, before reading any settings."""
    if homes not in (80, 320):
        raise ValueError("unverified size")
    turn = 2*arb.pi()
    rho = (3+arb(5).sqrt())/2
    unit = arb(1)/12
    c = arb(3).log()/turn
    x = turn*(TURNS+unit)
    k = x/c
    a = (homes*6*arb(3).sqrt()/(16*arb.pi())).sqrt()
    scale = (1+(k*a)**2).sqrt()

    def intercept(h):
        return c*h*(h*h).log()/turn

    n = align(nearest(intercept(scale)), 1, rho)
    # Invert the intercept near the nominal radius. All claims below
    # are checked on the final radius, without trusting the iteration.
    for _ in range(5):
        scale = (scale-(intercept(scale)-n)*turn/(c*((scale*scale).log()+2))).mid()
    m = align(DEN*nearest(((TURNS+unit)*scale-20*B)/DEN)+20*B, DEN, rho)
    h = (m+unit)/(TURNS+unit)
    actual = (h*h-1).sqrt()/k
    d = intercept(h)
    errors = [abs(d-n), abs(rho*d-nearest(rho*d)),
              abs(rho*m-nearest(rho*m)), abs(rho*TURNS-nearest(rho*TURNS))]
    if not (TURNS % (20*DEN) == 0 and (m-20*B) % DEN == 0 and k > 2000
            and 3 < actual < 12 and abs(actual-a) < arb("1e-32")
            and all(e*turn < arb("1e-18") for e in errors)):
        raise ArithmeticError("lost a phase or the shell calibration")
    chi = (k*actual).asinh()
    # Bracket a second route, the delayed radial journey on the SAME grid.
    # After multiplying the winding equation by h, the required surplus
    # lies between -3 and 3. Check both endpoints for every such target.
    fast = arb(1)/1000
    surplus = 2*h*(k*actual).atan()*fast-2*chi*(1+fast*fast).sqrt()
    if not (2*chi > 3 and surplus > 3 and arb.pi()/6/c < 3
            and 2*chi/k < arb(1)/1000 and k/(20*23) > 2*chi):
        raise ArithmeticError("too little time for messages")
    # At most sixteen legs in a write. Each goes directly to its next site.
    minimum = (m+unit-16*d-1)/(TURNS+unit)
    if not minimum > arb("1e60"):
        raise ArithmeticError("short flight")
    return dict(m=m, n=n, scale_error=float(actual-a), minimum=float(minimum),
                phase_errors=[float(turn*e) for e in errors])


def report():
    with ctx.workprec(768):
        examples = {n: profile(n) for n in (80, 320)}
    periods = delay = signs = 0
    for key, record in cf.bookings().items():
        info, _, reads = cf.delivery(key)
        legs, rounds = winding.plan(info)
        _, _, waits = seal.read(key, record)
        if len(legs) not in examples or rounds > 23 or waits.max() > rounds+1:
            raise ValueError("wrong timetable")
        periods += reads.size
        delay += int(waits.sum())
        signs += np.count_nonzero(reads)+len(waits)
    # Four legs per home in aggregate even when exchanged. Bound the
    # sign probability change by the accumulated norm error.
    if 10*periods+delay >= 2*10**6:
        raise ArithmeticError("joint probability budget exceeded")
    return dict(turns=TURNS, denominator=DEN, examples=examples, signs=int(signs),
                periods=periods, delivery=delay,
                remainder=shell_flight.angle_error(2000, 49, 1000))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
