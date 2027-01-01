"""Synthetic locality checks in the static spherical example. Run python3 -IBS."""

from cmath import exp
from decimal import Decimal as D, localcontext
from math import pi, sin, sqrt


def corner_checks():
    # Length unit L and time unit L/c. Independent of the phase or Ramsey beat.
    a, b, r, s = D(".001"), D(".002"), (D(1), D(2)), (D(4), D(8))
    for outer in s:
        ratios, windows = [], []
        for inner in r:
            mass = a - a*a/(2*inner)
            q = (1-2*mass/outer).sqrt()
            z = q-b/outer
            pressure = (1/(q*z)-1)/4
            ratios.append(pressure)
            # Invert a local pressure reading without the inner branch label.
            x = b/outer
            qq = (x + (x*x + 4/(1+4*pressure)).sqrt())/2
            assert abs(outer*(1-qq*qq)/2 - mass) < D('1e-48')
            travel = outer-r[1]+2*mass*((outer-2*mass)/(r[1]-2*mass)).ln()
            edge = (1-2*mass/r[1]).sqrt()
            # Simultaneous centres in gap time. B integrates for 0.5 L/c.
            windows.append(2*edge*(travel - D('.25')/q))
        assert ratios[1] > ratios[0]
        print(f"S={outer}, pressure split {ratios[1]-ratios[0]:.10g}, "
              f"window below {min(windows):.10f} L/c")


def replacement():
    # Four local encodings in three mass sectors. Use arbitrary exterior phases
    # to check the algebra, without assuming additive gravitational energy.
    sector = (0, 1, 1, 2)
    phases = ((0., .5), (.22, .93), (.5, 1.17))

    def probabilities(pair, erase):
        # A mixes a pair. B measures X. Sum coherently inside each retained tag.
        rates = []
        for local in range(4):
            for sign in (1, -1):
                tags = [0j] * 3
                for source, mass in enumerate(sector):
                    if local in pair and source in pair:
                        coeff = (-1 if local == source == pair[1] else 1) / sqrt(2)
                    else:
                        coeff = int(local == source)
                    u, v = phases[mass]
                    tags[mass] += coeff * (exp(1j*u)+sign*exp(1j*v))/4
                rates.append(sum(abs(v)**2 for v in tags) if erase else abs(sum(tags))**2)
        assert abs(sum(rates)-1) < 1e-14
        return rates

    for pair in ((1, 2), (0, 3)):
        coherent, dephased = [probabilities(pair, erase) for erase in (False, True)]
        gap = max(abs(x-y) for x, y in zip(coherent, dephased))
        if pair == (1, 2):
            assert gap < 1e-14
        else:
            assert gap > .1  # Outside the allowed class.


def check_pressure():
    # Columns of the joint amplitude with ordered output (tag, pointer).
    for error in (0., .01, .2, .5):
        a, b = sqrt(1-error), sqrt(error)
        u, v = (a, 0, b, 0), (0, b, 0, a)
        assert abs(sum(t*t for t in u)-1) < 1e-14
        assert abs(sum(t*t for t in v)-1) < 1e-14
        assert sum(t*w for t, w in zip(u, v)) == 0
        assert abs(sum(t*t for t in u[2:])-error) < 1e-14
        assert abs(sum(t*t for t in v[:2])-error) < 1e-14

        def plus(sign):
            w = [(x+sign*y)/sqrt(2) for x, y in zip(u, v)]
            return sum((w[k]+w[k+1])**2/2 for k in (0, 2))

        assert abs(plus(1)-plus(-1)-2*a*b) < 1e-14


def compare():
    # Compare logical Born projections to a local mixture for the four parities.
    for angle in (0, .2, pi/2, pi, 1.7*pi, 2*pi):
        amp = [exp(-1j*angle*(1,-1,-1,1)[i]/4)/2 for i in range(4)]
        s = sin(angle/2)
        d = sqrt(1+s*s)
        p = (1+(1-s*s)/d)/2
        errors, bell = [], 0
        for x in (0, 1):
            for y in (0, 1):
                corr = 0j
                for i, v in enumerate(amp):
                    f = (1j*(-1)**(i//2)) if x else 1
                    corr += v*f*(amp[i ^ 3].conjugate() +
                                 (-1)**(y+i)*s*amp[i ^ 2].conjugate())/d
                assert abs(corr - (1 if x == 0 else (-1)**y*s*s)/d) < 1e-14
                bell += (-1)**(x*y)*corr.real
                # Shared classical table. Check the error for actual parity events.
                success = 0.
                for sign in (-1, 1):
                    for spare in (-1, 1):
                        for w, left, right in ((p, (sign, spare), (sign, sign)),
                                               (1-p, (spare, sign), (sign, -sign))):
                            success += (left[x] == right[y])*w/4
                errors.append(abs(success-(1+corr.real)/2))
        assert abs(bell-2*d) < 1e-14
        assert max(abs(e-(d-1)/4) for e in errors) < 1e-14
    print("At pi, sharp maximum parity error", (sqrt(2)-1)/4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    with localcontext() as ctx:
        ctx.prec = 60
        corner_checks()
    replacement()
    check_pressure()
    compare()
