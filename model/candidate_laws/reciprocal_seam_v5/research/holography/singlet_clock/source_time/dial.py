"""Read the electric phase per pair and the paired rate from terminal Y counts."""

from dataclasses import dataclass
import json
from pathlib import Path

from flint import acb, arb, ctx


def readings(counts, n):
    if n <= 0 or any(not 0 <= t <= n for t in counts):
        raise ValueError("Invalid frequencies")
    # Simultaneous over at most 320 questions. Include sampler rounding.
    e = (arb(86000).log()/(2*n)).sqrt().upper() + arb("1e-9")
    return [arb(t)/n + arb(0, e.upper()) for t in counts]


@dataclass(frozen=True)
class Dial:
    trials: int
    base: arb
    contrast: acb
    delay: acb

    def fringe(self, triple):
        p, q, _ = readings(triple, self.trials)
        return quadratures(p-self.base, q-self.base, self.delay)/self.contrast

    def accepts(self, fringe, triple):
        expected = [self.base+(self.contrast*fringe*self.delay**i).real for i in range(3)]
        return all(p.overlaps(q) for p, q in zip(expected, readings(triple, self.trials), strict=True))


def quadratures(x, y, delay):
    return acb(x, (x*delay.real-y)/delay.imag)


def calibrate(reference, n):
    p, q, r, s = readings(reference, n)
    if 0 in r-q:
        raise ValueError("Unresolved delay")
    cosine = (s-r+q-p)/(2*(r-q))
    if not abs(cosine) < 1:
        raise ValueError("Unresolved orientation")
    delay = acb(cosine, -(1-cosine**2).sqrt())
    base = (r+p-2*cosine*q)/(2*(1-cosine))
    amplitude = quadratures(p-base, q-base, delay)
    if not abs(amplitude) > 0:
        raise ValueError("Unresolved contrast")
    return Dial(n, base, amplitude, delay)


def infer(fringe):
    if not abs(1-fringe) > 0:
        raise ValueError("Unresolved pair interval")
    w = 1/(1-fringe)**2
    phase = 2*arb.atan2(arb(1), -2*w.imag)
    disagreement = 2*(1-2*w.real)/(1+4*w.imag**2)
    if not disagreement > 0 or disagreement > arb(1)/2:
        raise ValueError("Unresolved or incompatible polar probability")
    return disagreement, phase


def first(d, phase, delay=1):
    z = acb(0, -phase).exp()*delay
    return 1-(1-z)/(1-(1-d)*z).sqrt()


def predict(dial, triple):
    f = dial.fringe(triple)
    d, phase = infer(f)
    if not dial.accepts(first(d, phase), triple):
        raise ValueError("Incompatible first tick")
    return d, phase, f, first(d, phase, dial.delay)


def root(z):
    """Keep the imaginary part narrow when the enclosure crosses the positive axis."""
    if not z.real > 0:
        raise ValueError("Unresolved return branch")
    r = ((abs(z)+z.real)/2).sqrt()
    return acb(r, z.imag/(2*r))


@dataclass(frozen=True)
class Returns:
    pair: acb
    same: acb
    signed: acb

    def limits(self):
        lo = abs(self.pair-self.same).lower()
        hi = 1-max(abs(self.same+self.signed).lower(), abs(self.same-self.signed).lower())
        if lo > hi or lo > arb(1)/2:
            raise ValueError("Incompatible paired records")
        return max(arb(0), lo), min(hi.upper(), arb(1)/2)

    def stop(self, x):
        a = 1-self.signed*x
        b = 1-self.same*x
        return 1-(1-self.pair*x)*root(a)/root(b)


def recover(pair, ordinary, changed, delay):
    """Solve the two first-return equations without a fixed phase per pair."""
    if not (abs(1-ordinary) > 0 and abs(1-changed) > 0 and abs(delay) > 0):
        raise ValueError("Unresolved first tick")
    q = ((1-pair)/(1-ordinary))**2
    r = ((1-pair*delay)/(1-changed))**2
    if not abs(r-q) > 0:
        raise ValueError("Unresolved service contrast")
    signed = ((1-q)-(1-r)/delay)/(r-q)
    same = 1-q+q*signed
    inferred = Returns(pair, same, signed)
    inferred.limits()
    if not (inferred.stop(1).overlaps(ordinary) and inferred.stop(delay).overlaps(changed)):
        raise ValueError("Incompatible return branch")
    return inferred


def variable(dial, pair, ordinary, extra):
    return recover(dial.fringe(pair), dial.fringe(ordinary), dial.fringe(extra), dial.delay)


def observations():
    return json.loads(Path(__file__).with_name("ticks.json").read_bytes())


if __name__ == "__main__":
    data = observations()
    with ctx.workprec(96):
        meter = calibrate(data["reference"], data["n"])
        for row in data["runs"]:
            d, phi, fringe, changed = predict(meter, row["ticks"][0])
            ok = meter.accepts(changed, row["extra"])
            fit = variable(meter, row["pair"], row["ticks"][0], row["extra"])
            lo, hi = fit.limits()
            held = meter.accepts(fit.stop(meter.delay**2), row["twice"])
            print(row["service"], row["word"], d, phi, abs(fringe), ok,
                  float(lo), float(hi), held)
