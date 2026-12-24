"""Conditional angular area, openness and volume derivatives on the same questions."""

from dataclasses import dataclass

import numpy as np

from ...unison_loom import rim, volume
from ...unison_loom.reader import S

W = rim.V0
PHI = volume.contraction(W)
DELTA = W-PHI
EXCHANGE = rim.SLOPE*np.log(4)


def split(x, y):
    """The two independent scalar noises have variance 9/2 and 9 respectively."""
    return x+y/np.sqrt(2), x-np.sqrt(2)*y


def response(v, order=1, variance=4.5):
    """Conditional moment of exp(-P²/3)."""
    denom = 3+2*order*variance
    return np.sqrt(3/denom)*np.exp(-4*order*(1-v)/denom)


def read(p, q):
    return np.exp(-p*p/3), 1-(q*q-9)/4


@dataclass
class Contrast:
    value: float
    variance: float
    scale: float

    def minus(self, other):
        """For estimates with independent conditional errors."""
        return Contrast(self.value-other.value, self.variance+other.variance,
                        max(self.scale, other.scale))

    def radius(self, risk=.05):
        tail = np.log(2/risk)
        return np.sqrt(2*tail*self.variance)+self.scale*tail

    def report(self, unit=1.):
        return dict(value=float(unit*self.value), se=float(unit*np.sqrt(self.variance)),
                    radius95=float(unit*self.radius()))


class Fit:
    def __init__(self, x, observed, variance, scale):
        features = np.stack((np.ones_like(x), x))
        weighted = features/variance
        self.weights = np.linalg.solve(weighted@features.T, weighted)
        self.observed = observed
        self.variance = variance
        self.scale = scale

    def estimate(self, intercept, slope, offset=0.):
        w = np.array([intercept, slope])@self.weights
        return Contrast(float(w@self.observed+offset), float((w*w)@self.variance),
                        float(np.max(abs(w))*self.scale))


def volume_slope(a, b):
    """Angular volume slope in units of 2 pi sqrt(q0) along the proposed change."""
    return DELTA*b*np.sqrt(a/(1-a))-1.5*volume.ball(a)


def volume_limits(z0, gain):
    """Project a simultaneous confidence rectangle using all interior extrema."""
    da, db = z0.radius(.025), gain.radius(.025)
    lo, hi = z0.value-da, z0.value+da
    if not 0 < lo <= hi < 1:
        return None
    values = []
    for b in (gain.value-db, gain.value+db):
        points = [lo, hi]
        disc = 1-4*DELTA*b/3
        if disc >= 0:
            points += [v for v in (.5-.5*np.sqrt(disc), .5+.5*np.sqrt(disc)) if lo < v < hi]
        values.extend(volume_slope(a, b) for a in points)
    return dict(value=float(volume_slope(z0.value, gain.value)),
                interval95=[float(min(values)), float(max(values))])


def infer(v, h, z):
    """Compare separately inferred area and openness. Each involves two fit coefficients."""
    mean = response(v)
    part = Fit(mean-rim.H0, h, response(v, 2)-mean*mean, 1/3)
    radius = Fit(v-W, z, (2*9**2+4*9*4*(1-v))/16, 4.5)
    z0, gain = radius.estimate(1., 0.), radius.estimate(0., 1.)
    # Angular loss in qv units. For openness divide by the calibrated exchange rate.
    area = radius.estimate(1., -DELTA)
    factor = 1/(S*rim.H0)
    outside = part.estimate(factor, -DELTA, -factor*rim.OFFSET)
    return dict(admitted=len(v), h0=part.estimate(1., 0.).report(),
                h_gain=part.estimate(0., 1.).report(), z0=z0.report(), z_gain=gain.report(),
                volume=volume_limits(z0, gain), area_loss=area.report(),
                openness_loss=outside.report(EXCHANGE),
                difference_nats=outside.minus(area).report(EXCHANGE),
                fixed_angle_openness_loss=part.estimate(factor, 0., -factor*rim.OFFSET).report(EXCHANGE),
                fixed_angle_area_loss=z0.report())


def checks(v, p, q, h, z, rotated):
    """Compare the fresh survey error with a deliberate reuse of the blank noise."""
    n = len(v)
    m = response(v)
    a2 = 4*(1-v)
    variance = (2*9**2+4*9*a2)/16
    w = (h-m)/n
    distinct = Contrast(float(w@(z-v)), float((w*w)@variance), 4.5*max(abs(w)))
    shared = -(p*p-a2-4.5)/4
    covariance = m*(15*a2/16+27/8)/4
    variance_cap = (2*4.5**2+4*4.5*a2)/16

    def bounded(obs, expected, second):
        bound = Contrast(float(obs.mean()), float((second-expected**2).sum()/n**2), 1/(3*n))
        return dict(value=bound.value, expected=float(expected.mean()),
                    radius95=float(bound.radius()))

    def survey(obs, signals):
        bound = Contrast(float(obs.mean()), float((2*9**2+4*9*signals).sum()/(16*n**2)), 4.5/n)
        return dict(value=bound.value, expected=float(1-signals.mean()/4),
                    radius95=float(bound.radius()))

    return dict(
        independent_product=distinct.report(),
        shared_product=dict(value=float(w@shared), expected=float(covariance.mean()),
                            radius95=float(np.sqrt(20*variance_cap.sum())/n)),
        h=bounded(h, m, response(v, 2)), z=survey(z, a2),
        rotated_h=bounded(rotated[0], response((1+v)/2), response((1+v)/2, 2)),
        rotated_z=survey(rotated[1], 2*a2),
        reversed_h=bounded(np.exp(-q*q/3), response(v, variance=9.), response(v, 2, 9.)))


def audit(rows):
    """Errors are conditional on settings and admission. No sign values set the axis."""
    accept = rows['accept']
    selected = rows[accept]
    x, y, v = (selected[k] for k in ('x', 'y', 'v'))
    p, q = split(x, y)
    h, z = read(p, q)
    out = infer(v, h, z)
    u = rows['uniform']
    blank = np.full(len(rows), rim.threshold(0., 0.))
    blank[accept] = rim.threshold(1., h)
    forecast = np.full(len(rows), rim.threshold(0., 0.))
    forecast[accept] = rim.threshold(1., response(v))
    # A rotated axis has mean components (0,-a) up to sign, instead of (a,0).
    rotated = read(*split(y, -x))
    flags = u < blank
    out.update(offers=len(rows), blanks=int(flags.sum()), expected=float(forecast.sum()),
               bits=np.bincount(rows['bits'][~flags], minlength=4).tolist(),
               blank_radius95=float(np.sqrt(len(rows)*np.log(40)/2)),
               near={str(w): int((v <= w).sum()) for w in (W, .25, 1/16, 1/64, 1/256)},
               controls=checks(v, p, q, h, z, rotated))
    return out
