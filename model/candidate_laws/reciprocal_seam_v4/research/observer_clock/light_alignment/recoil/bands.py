"""Independent spectral witnesses for a kick, with all omitted modes charged."""

from math import sqrt
import json

import numpy as np
from numpy.polynomial import Chebyshev, Polynomial
from scipy.sparse import eye
from scipy.sparse.linalg import cg

from ..carrier_test.flight import Contact, Wave
from ..joint_price import bath, ground
from ..mobile import contact, purchases


LOW = 1.35
HIGH = 1.45


def overlap(a, b, ea, eb):
    """Lower bound on the real part allowing norm errors on both columns."""
    err = ea*(np.linalg.norm(b)+eb)+eb*np.linalg.norm(a)
    return float(np.vdot(a, b).real-err)


def low(step, seed, error, drift, pole, r=2.):
    """Test (1−M/L) q(M)² with a double pole at −r."""
    shifted = step.matrix+r*eye(step.matrix.shape[0], format="csr")
    columns = [seed.ravel()]
    errors = [error]
    for _ in range(2):
        z, flag = cg(shifted, columns[-1], rtol=1e-12)
        if flag:
            raise ValueError("Inverse iteration failed")
        residual = np.linalg.norm(shifted @ z-columns[-1])+step.leak(z.reshape(seed.shape))
        errors.append((errors[-1]+residual+drift*np.linalg.norm(z))/r)
        columns.append(z)
    # q(x) = r² (pole−x)/(pole (r+x)²). Its negative extremum has
    # magnitude r²/(4 pole (r+pole)).
    if not pole > 0 or r*r > 4*pole*(r+pole):
        raise ValueError("Low test is not a minorant")
    c = r*r/pole
    x = c*((pole+r)*columns[2]-columns[1])
    dx = c*((pole+r)*errors[2]+errors[1])
    y = ((LOW+r)*x-c*((pole+r)*columns[1]-columns[0]))/LOW
    dy = ((LOW+r)*dx+c*((pole+r)*errors[1]+errors[0]))/LOW
    return overlap(x, y, dx, dy)


def high(step, seed, error, drift, pole):
    """Use only the first four real propagated columns. Aliases cannot fake a hit."""
    if not 0 < HIGH < np.pi:
        raise ValueError("Invalid high threshold")
    response = Wave(seed.astype(complex), error)
    columns = [seed]
    errors = [error]
    for k in range(1, 5):
        response = step.count(response, parts=3, degree=16)
        columns.append(response.state.real.copy())
        errors.append(response.error+k*drift)

    def column(poly):
        a = poly.convert(kind=Chebyshev).coef
        return (np.tensordot(a, columns[:len(a)], axes=1), abs(a) @ errors[:len(a)])

    x = Polynomial([0, 1])
    y = np.cos(pole)
    h = np.cos(HIGH)
    q = (x-y)/(1+abs(y))*((1-x)/2)**2
    v, dv = column(q)
    w, dw = column(q*(h-x)/(1+h))
    return overlap(v, w, dv, dw)


def read(line, detuning):
    """Allow a residual static price difference between the two balanced locations."""
    gap = line.second_floor-line.energy-2*detuning
    if gap <= 0 or detuning < 0:
        raise ValueError("No isolated line")
    step = Contact(line)
    step.matrix -= line.energy*eye(step.matrix.shape[0], format="csr")
    seed = line.state*np.array([1., -1.])[:, None]
    tilt = detuning/gap
    error = sqrt(2)*(line.angle+tilt)
    drift = line.loss+2*detuning
    # At exact balance the sign has zero mean by symmetry. Remove every
    # possible elastic response caused by the residual bias.
    elastic = (2*tilt)**2
    a = low(step, seed, error, drift, 2*line.g)-elastic
    b = high(step, seed, error, drift, 2*line.g)
    return dict(low=max(0., a), high=max(0., b), elastic=elastic,
                low_signed=a, high_signed=b, gap=gap)


def compare(data=None):
    if data is None:
        data = purchases.acquire()
    field = bath.field()
    out = []
    for side, link in enumerate(bath.LINKS):
        v = contact.shift(bath.booking(field, (side,)), 0.)
        bins = max(data.held[p][x][1]-data.held[p][x][0]
                   for p in data.parks for x in link)
        width = bins*purchases.supplier.BIN
        for g in (bath.G, bath.G/2):
            line = ground.solve(v, 10, 5, g)
            out.append(dict(link=link, rate=g, bias=width, **read(line, width)))
    return dict(manifest_sha256=bath.source.waves.step.PIN, results=out)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
