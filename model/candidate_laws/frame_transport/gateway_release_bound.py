"""Integer Taylor propagation with a rational error budget for a passive port comparison."""
from fractions import Fraction
from functools import lru_cache
from math import ceil, factorial, isqrt

from mpmath import iv
import numpy as np
from scipy import sparse

from . import law


Q = 2**28
ORDER = 14


@lru_cache(maxsize=20)
def _hop(units):
    """Approximate -(1/2) exp(2 pi i k/20), certifying each scaled component to less than one unit."""
    angle = 2 * iv.pi * units / 20
    pair = -Q * law.phase(units) / 2
    real, imag = round(pair.real), round(pair.imag)
    if not (abs(-Q * iv.cos(angle)/2 - real) < 1 and abs(-Q * iv.sin(angle)/2 - imag) < 1):
        raise ArithmeticError('a rounded hopping element misses its interval')
    return real, imag


def _matrix(car, gate, twist):
    row, col, real, imag = [], [], [], []
    for a, b in car.seams:
        units = law.seam_units(law.B, a, b)
        if (a,b) == gate:
            units += law.B.load * twist
        x, y = _hop(units % 20)
        row.extend((b,a))
        col.extend((a,b))
        real.extend((x,x))
        imag.extend((y,-y))
    # Subtract (6 kappa + 3) I, a common phase. All absolute row sums of the exact matrix are 3.
    row.extend(range(car.n))
    col.extend(range(car.n))
    real.extend((car.degree-6) * (Q//2))
    imag.extend([0] * car.n)
    return tuple(sparse.csr_matrix((values, (row,col)), shape=(car.n,car.n), dtype=np.int64)
                 for values in (real, imag))


def _history(car, start, gate, twist):
    re, im = _matrix(car, gate, twist)
    # In each scalar product at most seven entries (each component <= Q) multiply
    # components <= 2Q. The two products, rounding offset and additions fit in int64.
    if np.max(car.degree) > 6 or 28*Q**2 + 2*ORDER*Q >= 2**63:
        raise ArithmeticError('integer accumulation outside its verified range')
    x, y = np.zeros(car.n, dtype=np.int64), np.zeros(car.n, dtype=np.int64)
    x[start] = Q
    for step in range(1, 81):
        u, v = x.copy(), y.copy()
        for k in range(1, ORDER+1):
            if max(np.abs(u).max(), np.abs(v).max()) > 2*Q:
                raise ArithmeticError('Taylor term exceeds the accumulator budget')
            den = 4*k*Q
            u, v = ((im @ u + re @ v + den//2)//den,
                    (im @ v - re @ u + den//2)//den)
            x += u
            y += v
        if step in (4,20,80):
            yield x*x + y*y


def certificate(loops, port, include_event=False):
    start, end = loops.walks[0][:2]
    gate = tuple(sorted((start,end)))
    histories = [_history(loops.car, start, gate, twist) for twist in (0,10)]
    # A rounded matvec term contributes <= sqrt(n)/Q in vector norm. For h=1/4,
    # h||A_rounded|| < 1, so at k>=2 its inherited error is at most half.
    e = Fraction(isqrt(loops.car.n) + 1, Q)
    step_error = 2*ORDER*e + Fraction(2,factorial(ORDER+1)) + Fraction(6,Q)
    if 80*step_error >= 1:
        raise ArithmeticError('the propagated state norm bound of two is unavailable')
    output = []
    for steps, left, right in zip((4,20,80), *histories, strict=True):
        error = steps*step_error
        # A binary event chosen by the predicted sign remains an available test on the full port record.
        event = np.flatnonzero(left > right)
        masses = [sum(int(p[j]) for j in event) for p in (left,right)]
        lower = Fraction(masses[0]-masses[1],Q**2) - 2*error*(2+error)
        a, b = int(left[port]), int(right[port])
        amplitude_bound = Fraction(isqrt(a)+isqrt(b)+2,Q)
        single = Fraction(abs(a-b),Q**2) - 2*error*amplitude_bound - 2*error**2
        row = {'state_norm_error_ppb': ceil(error*10**9),
               'TV_lower_ppm': max(0, int(max(lower,single)*10**6)),
               'selected_port_difference_lower_ppm': max(0, int(single*10**6))}
        if steps == 80:
            if lower <= 0:
                raise ArithmeticError('the precomputed passive event cannot distinguish the two laws')
            shots = ceil(10/lower**2)
            row['binary_test'] = {'shots': shots, 'event_size': len(event),
                                  'minimum_hits_for_published': ceil(shots * Fraction(sum(masses), 2*Q**2))}
            if include_event:
                row['binary_test']['event_ports'] = event.tolist()
        output.append(row)
    return output
