"""Independent counts for the opposed electric meters, coincidences and guide losses."""

from math import log, sqrt

import numpy as np

from . import clock, field, guide
from .clock import E, N, STOPS, UNIFORM
from .guide import RADIUS, RISK, TRIALS

H = log(2/RISK)/TRIALS


def receipt(level, delivery):
    """Count all four delivery patterns. Only two successes contribute to the difference."""
    rng = np.random.default_rng([2026120113, 65, level])
    r = delivery["probability"]
    rates = np.array([(1-r)**2, r*(1-r), (1-r)*r, r*r])
    held = rng.multinomial(TRIALS, rates)/TRIALS
    if np.max(abs(held-rates)) > RADIUS:
        raise ArithmeticError("Unaccounted refusal")
    # Solve the Bernstein inequality for an upper bound on the underlying probability.
    h = H
    upper = (sqrt(2*h)+sqrt(2*h+4*(held[-1]+2*h/3+2e-11)))/2
    radius = sqrt(2*h)*upper+2*h/3+2e-11
    if abs(held[-1]-r*r) > radius or held[-1] <= radius:
        raise ArithmeticError("Unresolved joint success")
    return float(held[-1]), radius


def measured(meter, level, delay, alternate):
    """Stratify by two successes. The other three strata have zero polarity contrast."""
    rng = np.random.default_rng([2026120113, 66, level, delay, int(alternate)])
    prices = np.empty((2, N, N))
    for k in np.ndindex(prices.shape):
        p = meter.hist[k].clip(min=0.)
        counts = rng.multinomial(TRIALS, p/p.sum())
        prices[k] = (counts/TRIALS) @ meter.work
    variance = delay/180 + 4.5/12
    radius = sqrt(2*variance*H)+4*(delay+1.5)*H/3+2e-11
    if np.max(abs(prices-meter.hist @ meter.work)) > radius:
        raise ArithmeticError("Work sample error")
    return E*(prices[0]-prices[1]), 2*E*radius


def compare(cal, delay, alternative, meter, delivery):
    level = delivery["level"]
    joint, err = receipt(level, delivery)
    w, entry = measured(meter, level, delay, alternative)
    # Joint weighted signed work, expressed per original pair of guide launches.
    predicted = cal.forecast(2*delay)
    armed = delivery["measured"]
    error = err + (2*armed+RADIUS)*RADIUS
    if abs(joint-armed**2) > error:
        raise ArithmeticError("Independent delivery frequencies")
    budget = joint*(cal.allowance(2*delay)+N*entry)+error*np.linalg.norm(predicted, 2)
    miss = np.linalg.norm(joint*w-armed**2*predicted, 2)
    third = np.linalg.svd(joint*w, compute_uv=False)[2]
    # Even granting uncertainty to both claims, a rank-two table cannot achieve this.
    if not miss <= budget < third-joint*N*entry:
        raise ArithmeticError("Two dimensions remain tied")
    return dict(level=level, delay=delay, alternate=alternative, double=joint,
                miss=float(miss), bound=float(budget), third=float(third),
                contrast=float(joint*w[0, 0]/E), radius=entry,
                cost=float(2*(delivery["net"]+delivery["loading"])
                           + armed*(2*meter.spent+meter.increment
                                    +field.docking()+meter.initial.mean())))


def coincidence(cal, delay, meter):
    """A second detector asks for the same final port on independent charged trials."""
    rng = np.random.default_rng([2026120113, 67, delay])
    actual = np.linalg.matrix_power(clock.transfer(5), delay)
    equality = actual @ actual.T
    hits = rng.binomial(TRIALS, equality)/TRIALS
    if np.max(abs(equality-hits)) > RADIUS:
        raise ArithmeticError("Coincidence intervals")
    if np.max(abs(equality-UNIFORM-meter.contrast())) > 2e-11:
        raise ArithmeticError("Work fails to predict the coincidences")
    # A withheld mask is an incoherent mixture of ports, on separate independent arms.
    masks = clock.balanced()
    residual = masks @ (hits-UNIFORM-cal.forecast(2*delay)) @ masks.T
    if np.max(abs(residual)) > cal.allowance(2*delay)/6+RADIUS:
        raise ArithmeticError("Mixture discrepancy")
    return float(np.max(abs(residual)))


def experiment():
    cal = clock.measured()
    guides = [guide.survey(level) for level in range(1, 5)]
    for t in STOPS:
        joint = field.propagate(t)
        for alternate in (False, True):
            bank = field.bank(t, alternate, joint)
            discrepancy = coincidence(cal, t, bank)
            for report in guides:
                yield dict(coincidence=discrepancy,
                           **compare(cal, t, alternate, bank, report))


if __name__ == "__main__":
    for record in experiment():
        print(record, flush=True)
