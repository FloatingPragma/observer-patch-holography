"""Check both source gates under the two ordered v4 field strokes."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import comb

import numpy as np

from .........openwave.row_26 import q_generator, q_load, q_strokes
from . import bath, bounds, load, read


def initial(chart, gates, key, held):
    e = defaultdict(F)
    pulse = []
    for edge, sign in zip(gates, read.LOAD[key], strict=True):
        if held:
            q_strokes.q.fb.add(e, edge, F(3*sign))
        else:
            pulse.append((edge, sign*q_load.qa.PHASE))
    return q_load.kick(chart, e, pulse)


def mixed(values):
    joint, first, second = [values[k] for k in ("pair", "add", "hole")]
    return [joint[i]-first[1-i]-second[1-i] for i in range(2)]


def error(held, tolerance=F(1, 10**6)):
    """Error in the three-reading mixed cost bound, for fixed calibrations."""
    if tolerance < 0:
        raise ValueError("Check electric resolution")
    delta = [F(k*24, 9)*tolerance for k in (0, 1, 3, 10)]
    sizes = [F(3, 2)*F(4, 3)**k for k in range(4)]
    gram = []
    for k in range(7):
        i, j = k//2, (k+1)//2
        gram.append(delta[i]*sizes[j]+delta[j]*sizes[i]+delta[i]*delta[j])
    start = 0 if held else 1
    scale = F(1, 12) if held else bounds.ALPHA
    terms = [v/((2*i+1)*comb(2*i, i)) for i, v in enumerate(gram[start:])]
    return 3*scale*(sum(terms)+terms[-1]/2)


def costs(chart, gates, held):
    """Fixed rim links. Bound the principal work from three signed returns."""
    if bath.incidence(chart, gates, True)[0].shape[1] > 24**2:
        raise ValueError("Update the bound on local electric errors")
    control, principal = {}, {}
    for key in read.LOAD:
        control[key] = q_strokes.budget(q_strokes.energies(chart, initial(chart, gates, key, held)))
        mu = bounds.moments(chart, gates, key)
        if held:
            principal[key] = [x/12 for x in q_generator.enclose(mu)]
        else:
            principal[key] = bounds.bounds(mu)["work"]
    centre = {k: [v["costs"][0]]*2 for k, v in control.items()}
    return dict(control=control, principal=principal, centred_mixed=mixed(centre),
                principal_mixed=mixed(principal), resolution=error(held))


def switched_work(field, static, response, t):
    """Centred field work at the two gates, with response including analyser phase."""
    weight = field.quanta*np.sin(field.omega)
    delayed = weight @ np.exp(-1j*field.omega*t)
    start = (static+weight.sum())/2
    returned = (weight.sum()-delayed.real)/2
    delivered = (weight.sum()-(response*delayed).real+static*(1-response.real))/2
    return [start, returned+delivered-start]


class Strokes:
    """Free shears in raw coordinates. Use singular pairs for the vacuum metric."""

    def __init__(self, chart, gates, rim):
        c, self.drive, area = load.completion(chart, gates, rim)
        self.b = c/(3*np.sqrt(area)[:, None])
        left, singular, right = np.linalg.svd(self.b, full_matrices=False)
        active = singular > 1e-10
        self.left = left[:, active].T
        self.k = singular[active]
        self.right = right[active]
        self.sine = self.k*np.sqrt(1-self.k**2/4)

    def correlation(self, key, held, writes):
        j = self.drive @ read.LOAD[key]
        e = 3*j if held else np.zeros(len(j))
        y = np.zeros(len(self.b)) if held else -9*(self.b @ j)
        a, b = self.right @ e, self.left @ y
        static = np.linalg.norm(e-self.right.T @ a)**2/108
        for _ in range(writes):
            y -= self.b @ e
            e += self.b.T @ y
        da, db = self.right @ e-a, self.left @ y-b
        norm = np.sum((da**2+db**2-self.k*da*db)/self.sine)/108
        phase = np.sum((a*db-b*da)/self.k)/108-static*writes
        return np.exp(-norm/2+1j*phase)


def run():
    chart, gates, source, digest = read.apparatus()
    full = load.solve(chart, gates, "double")
    # Field alone. Read the recombination at zero relative material phase.
    field_gates = {k: switched_work(v.field, v.static, v.phase(4), 4)
                   for k, v in full.items()}
    return dict(manifest=source["manifest"], flux_sha256=digest, gates=gates,
                pulse=costs(chart, gates, False), held=costs(chart, gates, True),
                centred_four_write_work=field_gates)


if __name__ == "__main__":
    print(json.dumps(run(), default=str, allow_nan=False))
