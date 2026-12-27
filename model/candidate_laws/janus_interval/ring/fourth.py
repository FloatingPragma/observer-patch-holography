"""Fourth moments of the two consecutive local differences on a shared contact."""

from collections import Counter
from fractions import Fraction
from math import sqrt

import numpy as np

from ...janus_carry.trial import neighbours
from . import reader


def pair_columns(faces, passes):
    """Integer coefficients on (s,x,w) in destination, origin order, plus common scale."""
    d = np.array(list(map(len, faces)))
    adj = np.array([[j in row for j in range(len(faces))] for row in faces])
    i, j = np.nonzero(adj)
    unit = np.diag(30//d)
    inside, outside = unit[:, i], unit[:, j]
    p = unit @ adj
    if passes == 0:
        x, y = inside, outside
        scale = 30
    elif passes == 1:
        forward = 2*p @ inside-30*outside
        x = np.hstack((3*forward+60*outside, 4*forward, forward))
        y = np.hstack((30*inside+4*p @ outside, 120*inside, 30*inside))
        scale = 6*30**2
    elif passes == 2:
        def twice(row):
            h = 4*p @ p @ row
            return np.hstack((2700*row+h, 2700*row-h, 900*row))

        x, y = twice(inside), twice(outside)
        scale = 6*30**3
    else:
        raise ValueError("Unknown preparation")
    # x is the first incoming mean, y the preceding outgoing mean.
    return 30*x, 2*p @ x-30*y, 30*scale


def witness(x, y, scale, imaginary):
    """Squared ratio R^2 and the normalized fourth cumulant loss Z, both exact."""
    pairs = [(int(a), int(b)) for a, b in zip(x, y, strict=True) if a or b]
    u = sum(a*a for a, _ in pairs)
    v = sum(a*b for a, b in pairs)
    w = sum(b*b for _, b in pairs)
    det = u*w-v*v
    if det <= 0 or imaginary <= 0:
        raise ValueError("A nonsingular comparison and positive gain are required")
    r2 = Fraction(det, scale**4)/imaginary**2
    loss = [w*a*a-2*v*a*b+u*b*b for a, b in pairs]
    assert sum(loss) == 2*det
    z = Fraction(sum(t*t for t in loss), 4*det**2)
    return r2, z


def excluded(r2, z, copies=1):
    """A negative required expectation of the square of the lowering operator."""
    if r2 < 1:
        raise ValueError("The pair already fails the second moment test")
    if copies < 1 or not 0 <= z <= 1:
        raise ValueError("Invalid copy count or projection")
    return (1+r2*(1-z/copies))**2 < 4*r2


def survey(passes):
    _, faces, _ = reader.surface(neighbours(1))
    first, second, scale = pair_columns(faces, passes)
    for i, row in enumerate(faces):
        for j in row:
            if j <= i:
                continue
            gain = Fraction(1, 2*len(row))+Fraction(1, 2*len(faces[j]))
            yield witness(first[i]-first[j], second[i]-second[j], scale, gain)


if __name__ == "__main__":
    for passes in range(3):
        for (r2, z), count in Counter(survey(passes)).items():
            r = sqrt(r2)
            value = ((r-1)**2-float(z)*r2)/2
            print(passes, count, f"R={r:.8f} Z={float(z):.8f} fourth={value:.8f}",
                  "excluded" if excluded(r2, z) else "compatible")
