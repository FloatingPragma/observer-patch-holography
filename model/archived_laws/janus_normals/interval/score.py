"""Cross-predict the last verdict. Input consists only of integer counts from the books."""

from cmath import exp
from itertools import product
from math import fsum, log, pi, sqrt

from . import run
from ..rotor import rate

H = 1-exp(1j*pi/5)
Z = sqrt(2*log(2*128/.0099))
ARMS = {1: "split", -1: "bundled"}
EXACT = {1: (3, 1), -1: (4, 0)}


def transform(ab, t):
    a, b = ab
    return 1/(1+t*(a+b*t))


def inverse(full, thin):
    u = 1/full-1
    a = (16*(1/thin-1)-u)/3
    return a, u-a


def calibration(rows, arm):
    readings = []
    for tag in (1, -1):
        outcomes = {y: n for a, b, y, n in rows if (a, b) == (arm, tag)}
        n = outcomes[1]+outcomes[-1]
        readings.append((outcomes[1]/n, n))
    return readings


def forecast(readings, t):
    """Enclose the image of the two latch intervals, including complex arguments."""
    predicted = transform(inverse(*(p for p, _ in readings)), t)
    ends = [(p-Z/(2*sqrt(n)), p+Z/(2*sqrt(n))) for p, n in readings]
    if any(low <= 0 for low, _ in ends):
        raise ValueError("No useful lower bound on survival")
    # Denominator is affine in the two reciprocals. Use its farthest corner.
    error = max(abs(1/transform(inverse(x, y), t)-1/predicted) for x, y in product(*ends))
    if error*abs(predicted) >= 1:
        raise ValueError("Unresolved inverse")
    return predicted, error*abs(predicted)**2/(1-error*abs(predicted))


def coefficients(key):
    k, i, j, d, e = key
    direct = k/2 if abs(k) == 2 else k/sqrt(5)
    b = (i+j*sqrt(5))/5
    c = d*rate.VOLUMES[1]+e*rate.VOLUMES[2]
    return direct-b, b, c


def projection(rows, arm, tag=0):
    """Project w-a or clear*(w-a) onto the actual two-column probe design."""
    data = []
    for switch, setting, *key, y, w, n in rows:
        if switch != arm or (tag and setting != tag):
            continue
        a, b, c = coefficients(key)
        data.append((n, b, c, w-a if not tag or y == 1 else 0.))
    bb = fsum(n*b*b for n, b, c, v in data)
    bc = fsum(n*b*c for n, b, c, v in data)
    cc = fsum(n*c*c for n, b, c, v in data)
    det = bb*cc-bc*bc
    if det <= 0:
        raise ValueError("Missing a transverse direction")
    x = fsum(n*b*v for n, b, c, v in data)
    y = fsum(n*c*v for n, b, c, v in data)
    return complex(cc*x-bc*y, bb*y-bc*x)/det, (cc/det, -bc/det, bb/det)


def aligned(rows, arm):
    """At full sensitivity compare signed agreement on a collinear probe."""
    means, sizes = [], []
    for sign in (1, -1):
        values = [(k*w//2, n) for a, t, k, i, j, d, e, y, w, n in rows
                  if (a, t, y) == (arm, 1, sign) and abs(k) == 2 and i]
        size = sum(n for v, n in values)
        sizes.append(size)
        means.append(sum(v*n for v, n in values)/size)
    return means[0]-means[1], Z*sqrt(sum(1/n for n in sizes)), sizes


def switch_score(rows):
    terms = [(arm*coefficients(key)[2]*w, n) for arm, _, *key, y, w, n in rows]
    return fsum(v*n for v, n in terms)/sqrt(fsum(v*v*n for v, n in terms))


def two_point(ab):
    """The rival with mass at zero and at one positive exposure."""
    p, full = transform(ab, .25), transform(ab, 1)
    left, right = 0., p
    for _ in range(60):
        x = (left+right)/2
        if 1+x+x*x+x**3 < (1-full)/(1-p):
            left = x
        else:
            right = x
    zero = (p-x)/(1-x)
    return zero, -4*log(x)


def tail(readings, phase, matrix):
    """Extra analysis. Bound the long-interval fraction in the Poisson representation."""
    (full, n), (thin, m) = readings
    x, y, z = matrix
    lower = .98-1.55*thin-.35*full+.8*phase.real-.45*phase.imag
    square = .8**2*x-2*.8*.45*y+.45**2*z+.35**2/(4*n)+1.55**2/(4*m)
    return lower, Z*sqrt(square)


def report(training, test):
    print("Level", test["level"], "signed switch score", round(switch_score(test["rows"]), 4))
    for arm, name in ARMS.items():
        rates = calibration(training["rows"], arm)
        ab = EXACT[arm]
        zero, positive = two_point(ab)
        alt = zero+(1-zero)*exp(-positive*H)
        print(name, rates, "inferred", inverse(*(p for p, _ in rates)))
        print("  rival", alt, "aligned difference", aligned(test["rows"], arm))
        for tag, s in ((0, 0), (1, 1), (-1, .25)):
            phase, matrix = projection(test["rows"], arm, tag)
            prediction, radius = forecast(rates, H+s)
            print(f"  s={s} measured {phase:.6f} ± {Z*sqrt(matrix[0]):.6f},"
                  f" {Z*sqrt(matrix[2]):.6f} predicted {prediction:.6f} ± {radius:.6f}"
                  f" exact {transform(ab, H+s):.6f}")
            if not tag:
                print("  tail score and margin", tail(rates, phase, matrix))


if __name__ == "__main__":
    rows = run.records()
    for training, test in zip(rows[::2], rows[1::2], strict=True):
        report(training, test)
