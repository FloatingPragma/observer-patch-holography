"""Isolate an impulse scale for each group from three independent meters."""

import numpy as np
from scipy.stats import norm

from ...unison_loom import balance, reader, sweep
from ..two_readings import allocation
from . import compare, survey

D = np.eye(survey.FULL)[4:]-np.eye(survey.FULL)[:-4]
T = np.cumsum(D[:, ::-1], axis=1)[:, ::-1]


class Instrument:
    def __init__(self, placement, info):
        self.pair = reader.layout(info).pair
        self.incidence = balance.design(info)[0]
        coherent, self.sign = sweep.oriented(info)
        self.c = coherent.T
        self.size = abs(self.c).sum(axis=1)
        self.groups = {str(d): r.corners for d, r in placement.at.items()}
        for name, group in self.groups.items():
            owners = placement.faces[placement.stations[name]]
            if not np.isin(group, owners).all():
                raise ValueError('missing station')
        # A constant potential on all corners has zero contact differences.
        self.inverse = np.linalg.pinv(self.c.T.astype(float))

    def weights(self, group, opening, transfers):
        v = -.5*(D@opening-T@transfers)@self.c[group].T
        v -= v.mean(axis=1, keepdims=True)
        v -= v.mean(axis=0, keepdims=True)
        u = -.5*v@self.inverse[group]
        target = np.zeros((len(v), len(self.c)))
        target[:, group] = -.5*v
        np.testing.assert_allclose(u@self.c.T, target, atol=1.e-11, rtol=0.)
        np.testing.assert_allclose(u@self.incidence.T, 0., atol=1.e-11, rtol=0.)
        # Map the coherent weight back to each detector's own orientation.
        return v*self.sign[group]/self.size[group], u

    def observe(self, opening, transfers, close, force):
        result = {}
        for name, group in self.groups.items():
            w, u = self.weights(group, opening, transfers)
            a = np.sum(w*(T@force[:, group]))
            b = np.sum(u*(D@close-T@transfers))
            va = (39/25)*np.sum((T.T@w)**2)
            vb = 3*np.sum((D.T@u)**2)
            result[name] = [a, b, va, vb]
        return result

    def read(self, grid, info, tape):
        np.testing.assert_array_equal(grid.pair, self.pair)
        gains = allocation.appointments(info, tape, grid)[-1][:survey.FULL]
        following = (tape['lo'][1:survey.FULL+1]+tape['hi'][1:survey.FULL+1])/2
        g = tape['rate'][:survey.FULL, :, 1::2]@np.array([.4, -.6])
        return self.observe(following, gains, tape['close'][:survey.FULL], g)


def report(samples):
    z2 = norm.isf(.0002)**2
    results = {}
    for key in samples[0] if samples else ():
        a, b, va, vb = np.sum([row[key] for row in samples], axis=0).tolist()
        cover = compare.nonpositive(a*a-z2*va, -2*a*b, b*b-z2*vb)
        results[key] = dict(loop=a, electric=b, var_loop=va, var_electric=vb,
                            estimate=b/a if a else None, cover=cover)
    return results
