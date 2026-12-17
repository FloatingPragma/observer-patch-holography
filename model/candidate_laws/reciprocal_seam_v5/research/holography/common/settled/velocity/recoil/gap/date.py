"""Date the stop using only the two local clock panels, then predict the mark."""

from dataclasses import dataclass
from functools import cache
import json

from flint import acb, arb
import numpy as np

from . import reader, two_clocks as t

LIST_SEPARATION = .037
COUNT_SEPARATION = .0038


def proportions(row):
    if any(not isinstance(k, int) or not 0 <= k <= t.f.N for k in row):
        raise ValueError("Invalid clock or motion count.")
    return [arb(k)/t.f.N+arb(0, (arb(20)/t.f.N).sqrt()+arb("7e-11")) for k in row]


@cache
def filter_coefficients():
    # Keep one oriented harmonic of the return. Shift the samples in
    # service units. Constants and all five other harmonics vanish.
    root = arb(7).sqrt()
    z = acb(root, -3)/4
    a = (1+1/root)/9
    poly = [acb(1)/a]
    for v in (1, z.conjugate(), -z, -z.conjugate(), -z*z, -(z*z).conjugate()):
        poly = [(x-v*y)/(z-v) for x, y in zip([0]+poly, poly+[0], strict=True)]
    return z, poly


def colour(values):
    _, coeff = filter_coefficients()
    return sum(c*x for c, x in zip(coeff, values, strict=True))


def electric(values, x):
    a, b, c, d = values
    if not (d-c+b-a).overlaps(2*x*(c-b)):
        raise ValueError("The delay control disagrees with the clock.")
    # Opposite differences remove the common offset without fitting it.
    return acb(a-c, (x*(a-c)-(b-d))/(1-x*x).sqrt())


def locate(observed, grid, separation):
    hits = [j for j, candidate in enumerate(grid) if observed.overlaps(candidate)]
    if len(hits) != 1:
        raise ValueError("No unique sharp clock reading.")
    j, = hits
    point = grid[j].mid()
    centre = point/abs(point)
    radius = abs(grid[j]-centre)
    loss = 1-(observed*centre.conjugate()).real
    if not radius < separation or loss < 0:
        raise ValueError("Unresolved clock calibration.")
    return j, 2*loss/(separation-radius)**2


@dataclass
class Calibration:
    g: arb
    x: arb
    step: arb
    ref: acb
    lists: list
    counts: list

    @staticmethod
    def open(row):
        if len(row) != 11:
            raise ValueError("Incomplete clock.")
        raw = proportions(row)
        a, b, c, d = raw[7:]
        x = (d-c+b-a)/(2*(c-b))
        if not abs(x) < .1 or not colour(raw[:7]).contains(1):
            raise ValueError("Lost clock contrast.")
        step = x.acos()/t.STEP
        g = raw[1].sqrt().acos()
        z, _ = filter_coefficients()
        hands = [z**j for j in range(129)]
        charges = [acb((j*step).cos(), (j*step).sin()) for j in range(897)]
        for grid, sep in ((hands, LIST_SEPARATION), (charges, COUNT_SEPARATION)):
            if not all(abs(v-1) > sep for v in grid[1:]):
                raise ValueError("Clock separation too small.")
        return Calibration(g, x, step, electric(raw[7:], x), hands, charges)

    def decode(self, row):
        if len(row) != 11:
            raise ValueError("Invalid clock record.")
        raw = proportions(row)
        l, m = locate(colour(raw[:7]), self.lists, LIST_SEPARATION)
        k, n = locate(electric(raw[7:], self.x)/self.ref, self.counts, COUNT_SEPARATION)
        return l, k, m, n

    def central_band(self, b):
        # The observed squared link changes are ±3. Exchange and
        # electric angles are measured on the clock inputs only.
        g, u = self.g.mid(), self.step.mid()*3/2
        w = (g*g+u*u).sqrt()
        alpha = (u*w.tan()/w).atan()
        h = (b-2)*u+2*alpha
        return reader.Band((g*w.sin()/w).asin(), h, g+h+u-alpha, g)


def predict(cal, row, order):
    l, k, m, n = cal.decode(row)
    if not l or k % l or k < 2*l:
        raise ValueError("Clocks disagree on a repeated window.")
    b = k//l
    ready = [0]*(len(order)+1)
    for j in order:
        ready[j] = ready[j+1] = max(ready[j:j+2])+1
    if max(ready) > b:
        raise ValueError("The clock leaves too few visits for this order.")
    u, eps = cal.central_band(b).period(order, range(b))
    # Bound the calibration error before collecting the list phases.
    # At each matching the centered exchange and electric terms both
    # have unit norm. Duhamel gives the sum of their angular errors.
    eps += float(b*(cal.g.rad()+cal.step.rad()*3/2))
    v = np.linalg.matrix_power(u, l)
    readings = [arb(float(p), l*eps) for i in (0, 3) for p in
                (abs(v[i, i])**2, sum(abs(v[len(u)//2:, i])**2))]
    return (l, k), readings, m, n


def check(arm, order):
    cal = Calibration.open(arm["open"])
    results = [predict(cal, row, order) for row in arm["clocks"]]
    rates = set()
    for (date, forecast, _, _), labels, obs in zip(results, arm["dates"], arm["motion"], strict=True):
        if date != tuple(labels):
            raise ValueError("Wrong masked date.")
        rates.add(date[1]//date[0])
        if not all(a.overlaps(b) for a, b in zip(forecast, proportions(obs), strict=True)):
            raise ValueError("Motion missed.")
    if len(rates) != 1:
        raise ValueError("Changed rate.")
    return cal, rates.pop(), results


if __name__ == "__main__":
    data = json.loads(t.OUTPUT.read_bytes())
    for name, sizes in t.s.SIZES.items():
        for size in sizes:
            key = name+str(size)
            arm = data["arms"][key]
            cal, rate, results = check(arm, t.s.entry(name, size)["order"])
            print(key, len(results), rate, cal.step.str(9, more=True),
                  cal.g.str(9, more=True), max(float((a+b).upper()) for _, _, a, b in results))
