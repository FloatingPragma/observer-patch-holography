"""Integer Taylor propagation with a rational error budget for a passive port comparison."""
from fractions import Fraction
from functools import lru_cache
from math import ceil, factorial, floor, isqrt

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


def event_ports(rule):
    """Unpack the receipt's ascending port IDs, with bit zero assigned to the least ID in each byte."""
    packed = np.frombuffer(bytes.fromhex(rule['event_mask_lsb0_hex']), dtype=np.uint8)
    return np.flatnonzero(np.unpackbits(packed, bitorder='little')).tolist()


def _port_difference(left, right, port, error):
    a, b = int(left[port]), int(right[port])
    budget = 2*error*Fraction(isqrt(a)+isqrt(b)+2, Q) + 2*error**2
    return Fraction(a-b, Q**2), budget


def certificate(loops, port, include_event=False, native_records=None):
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
        if native_records is not None:
            for counts, probabilities in zip((left, right), native_records[:, len(output)], strict=True):
                # Taking componentwise absolute values contracts vector distance.
                discrepancy = np.linalg.norm(np.sqrt(counts)/Q - np.sqrt(probabilities))
                if not discrepancy <= float(error):
                    raise ArithmeticError('integer history disagrees with labelled native port probabilities')
        # A binary event chosen by the predicted sign remains an available test on the full port record.
        event = np.flatnonzero(left > right)
        masses = [sum(int(p[j]) for j in event) for p in (left,right)]
        published_min = Fraction(masses[0],Q**2) - error*(2+error)
        twisted_max = Fraction(masses[1],Q**2) + error*(2+error)
        lower = published_min - twisted_max
        delta, budget = _port_difference(left, right, port, error)
        single = abs(delta) - budget
        row = {'state_norm_error_ppb': ceil(error*10**9),
               'TV_lower_ppm': max(0, int(max(lower,single)*10**6)),
               'selected_port_difference_lower_ppm': max(0, int(single*10**6))}
        if steps == 80:
            if lower <= 0:
                raise ArithmeticError('the precomputed passive event cannot distinguish the two laws')
            shots = ceil(10/lower**2)
            cutoff = ceil(shots * Fraction(sum(masses), 2*Q**2))
            p_min = floor(published_min*10**9)
            p_max = ceil(twisted_max*10**9)
            margin = min(Fraction(p_min,10**9) - Fraction(cutoff-1, shots),
                         Fraction(cutoff, shots) - Fraction(p_max,10**9))
            if margin <= 0 or 2*shots*margin**2 < 5:
                raise ArithmeticError('the reported event bounds do not certify the integer hit threshold')
            launch, budget = _port_difference(left, right, start, error)
            row['launch_return_published_minus_twisted_lower_ppm'] = floor((launch-budget)*10**6)
            row['binary_test'] = {'shots': shots, 'event_size': len(event), 'minimum_hits_for_published': cutoff,
                                  'event_mask_lsb0_hex': np.packbits(left > right, bitorder='little').tobytes().hex(),
                                  'published_hit_probability_lower_ppb': p_min,
                                  'twisted_hit_probability_upper_ppb': p_max}
            if include_event:
                row['binary_test']['event_ports'] = event_ports(row['binary_test'])
        output.append(row)
    return output
