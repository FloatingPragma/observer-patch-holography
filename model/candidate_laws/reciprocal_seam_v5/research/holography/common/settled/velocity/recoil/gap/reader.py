"""Infer a bulk frequency and predict terminal comparisons from observer counts."""

from dataclasses import dataclass
import json
from pathlib import Path

from flint import arb
import numpy as np


@dataclass(frozen=True)
class Clock:
    amplitude: arb
    opening: arb
    step: arb

    def hit(self, t):
        return self.amplitude*(1+(self.opening+t*self.step).cos())/2


@dataclass(frozen=True)
class Band:
    mix: arb
    h: arb
    end: arb
    g: arb

    def gap(self):
        return 2*(self.mix.cos()*(self.h/2).sin()).asin()

    def speed2(self):
        mu = self.gap()
        return 4*self.mix.sin()**2*mu/mu.sin()

    def period(self, order, groups):
        # A diagonal rephasing has no effect on a sharp launch and terminal readings.
        n = len(order)+1
        phase = (-1.)**np.arange(n)*float(self.h.mid())
        phase[0] = float(self.end.mid())
        phase[-1] = float((2*self.g-self.end).mid())
        if n % 2:
            raise ValueError("This reader expects opposite end parities.")
        u = np.diag(np.exp(1j*phase))
        m = float(self.mix.mid())
        gate = np.array([[np.cos(m), 1j*np.sin(m)], [1j*np.sin(m), np.cos(m)]])
        for k in order:
            u[k:k+2] = gate @ u[k:k+2]
        error = len(groups)*self.mix.rad()+max(self.h.rad(), self.end.rad(),
                                               (2*self.g-self.end).rad())
        return u, float(error)+1e-10


def proportion(n, k):
    if not isinstance(k, int) or not 0 <= k <= n:
        raise ValueError("Invalid trial count.")
    # The Y marginal uses bins 0, 2 and 4. All five rounded cumulative
    # endpoints enter, each with a possible half-grid error.
    return arb(k)/n + arb(0, (arb(20)/n).sqrt()+arb("2.6e-9"))


def readings(data, key):
    shot = data["shots"][key]
    n = data["trials"]
    values = {}
    for label, bins in shot["readings"].items():
        if sum(bins) != n or any(v < 0 for v in bins):
            raise ValueError("Missing or repeated terminal outcomes.")
        if "/" in label:
            j, t = map(int, label.split("/"))
            a, b, c, d, e, _ = bins
            values[j, t] = tuple(proportion(n, k) for k in (a+b, c+d, a+c+e, a, c))
        else:
            yes, _ = bins
            values[label] = proportion(n, yes)
    return values


def clock(values):
    l = values["single"]
    amplitude = 1-4*(l-.5)**2
    phi = (2*values["open"]/amplitude-1).acos()
    end = (2*values[0, 16][2]/amplitude-1).acos()
    if not 0 < phi < end < arb.pi():
        raise ValueError("The charged reference has no resolved calibration.")
    return Clock(amplitude, phi, (end-phi)/16)


def cosine(values):
    a = values[0, 1][0]  # reflection probability r²
    b = 1-a
    if not 0 < a < 1:
        raise ValueError("Unresolved reflection.")
    p = values[3, 2][0]
    return (a**4 + 4*a*a*b*b - p)/(4*a**3*b)


def decode(values, neutral):
    g = neutral[0, 1][0].sqrt().acos()
    a = values[0, 1][0]
    b = 1-a
    x = cosine(values)
    y = (a*a + a*b*b - values[0, 2][0])/(2*a.sqrt()*a*b)
    if not (-1 < x < 1 and -1 < y < 1):
        raise ValueError("The alternating band is unresolved or excluded.")
    h = x.acos()/2
    return Band(a.sqrt().acos(), h, y.acos()-h, g)


def predict(shot, band, timer, start, stop):
    """Propagate a point launch. Read only the local order and the early estimates."""
    u, eps = band.period(shot["order"], shot["groups"])
    v = np.eye(len(u))[:, start]
    for t in range(1, stop+1):
        v = u @ v
        a = abs(v)**2
        back = arb(float(a[start]), t*eps)
        far = arb(float(a[len(v)//2:].sum()), t*eps)
        hit = timer.hit(t)
        yield t, (back, far, hit, back*hit, far*hit)


def audit(data, key):
    shot = data["shots"][key]
    name = "world" if key.startswith("world") else "sphere"
    obs = readings(data, key)
    band = decode(obs, readings(data, name+"_neutral"))
    timer = clock(obs)
    failures = []
    for j in (0, 3):
        last = max(x[1] for x in obs if isinstance(x, tuple) and x[0] == j)
        for t, prediction in predict(shot, band, timer, j, last):
            if (j, t) in obs and t > 2:
                for i, (pred, bank) in enumerate(zip(prediction, obs[j, t], strict=True)):
                    if (j, t, i) == (0, 16, 2):
                        continue  # Calibration of this phase clock.
                    if not pred.overlaps(bank):
                        failures.append((j, t, i))
    return band, timer, failures


def extra_hold(data, short, long):
    a, first, _ = audit(data, short)
    b, last, _ = audit(data, long)
    if not last.step > first.step:
        raise ValueError("No resolved extra interval.")
    return (b.h-a.h)/(last.step-first.step)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("counts.json").read_bytes())
    for key in data["shots"]:
        try:
            band, timer, failures = audit(data, key)
        except ValueError as exc:
            print(key, exc)
        else:
            print(key, "half gap", band.gap().str(7, more=True),
                  "per radian", (band.gap()/timer.step).str(7, more=True),
                  "misses", len(failures))
    for pair in (("world8", "world12"), ("sphere40", "sphere48"), ("sphere72", "sphere80")):
        print(*pair, "phase per extra clock radian", extra_hold(data, *pair).str(8, more=True))
