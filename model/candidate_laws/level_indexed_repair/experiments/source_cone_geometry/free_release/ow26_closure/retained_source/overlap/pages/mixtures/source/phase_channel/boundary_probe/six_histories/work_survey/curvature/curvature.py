"""Certify three-dimensional space-form fits to five landmarks and test a sixth.

certify_chart(squares) accepts a symmetric 5x5 or 6x6 list of lists of
fractions. The first five are the fit and index 5 is held. Curvatures are
signed in inverse squared work units. The sign and uniqueness certificates
are sufficient tests; a failed certificate raises ValueError.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt, lcm


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sign(value):
    return int(value > 0) - int(value < 0)


def perm_sign(perm):
    return (-1) ** sum(a > b for a, b in combinations(perm, 2))


def scaled_integer_matrix(matrix):
    scale = lcm(*(v.denominator for row in matrix for v in row))
    return [[int(scale * v) for v in row] for row in matrix], scale


def coefficients(q, order):
    """(2j)! times the coefficients of det(sum_m (q*x)^m/(2m)!)."""
    n = len(q)
    choose = [[comb(2 * j, 2 * k) for k in range(j + 1)] for j in range(order + 1)]
    powers = {v: [v**k for k in range(order + 1)] for row in q for v in row}
    stage = {0: [1] + [0] * order}
    for i in range(n):
        after = {}
        for used, old in stage.items():
            for j, entry in enumerate(q[i]):
                if used & (1 << j):
                    continue
                dest = after.setdefault(used | (1 << j), [0] * (order + 1))
                orientation = (-1) ** (used >> (j + 1)).bit_count()
                for k, factors in enumerate(choose):
                    dest[k] += orientation * sum(
                        c * old[k - r] * powers[entry][r] for r, c in enumerate(factors)
                    )
        stage = after
    return stage[(1 << n) - 1]


def even_tail_sign(q, start):
    """Dominate all opposite-sign exponents in every even moment from 'start'.

    2^n det(cosh(t sqrt(q))) is a finite signed sum of exponentials. Terms
    use exact multiplicities and rational enclosures for absolute exponents.
    """
    n = len(q)
    roots = sorted({entry for row in q for entry in row if entry})
    terms = Counter()
    for perm in permutations(range(n)):
        entries = [q[i][j] for i, j in enumerate(perm) if i != j]
        weight = perm_sign(perm) * 2 ** (n - len(entries))
        for signs in product((-1, 1), repeat=len(entries)):
            vec = tuple(
                sum(s for s, v in zip(signs, entries) if v == root) for root in roots
            )
            terms[min(vec, tuple(-v for v in vec))] += weight
    # Common dyadic denominator cancels in the following integer inequalities.
    lower_roots = [isqrt(v << 112) for v in roots]
    bounds = []
    for vec, weight in terms.items():
        if weight:
            mid = sum(a * b for a, b in zip(vec, lower_roots))
            error = sum(map(abs, vec))
            bounds.append((max(0, abs(mid) - error), abs(mid) + error, weight))
    lead = max(bounds)
    bounds.remove(lead)
    others = bounds
    low, _, weight = lead
    require(all(hi < low for _, hi, _ in others), "No isolated dominant exponent")
    power = 2 * start
    adverse = sum(abs(c) * hi**power for _, hi, c in others if c * weight < 0)
    require(adverse < abs(weight) * low**power, "Tail sign unresolved")
    return sign(weight)


def bernstein_split(bounds):
    """Exact Bernstein control values on each half of a closed interval."""
    left, right = [bounds[0]], [bounds[-1]]
    while len(bounds) > 1:
        bounds = [(a + b) / 2 for a, b in zip(bounds, bounds[1:])]
        left.append(bounds[0])
        right.append(bounds[-1])
    return left, right[::-1]


def spherical_windows(series, top, maximum):
    """Count all roots on [0,10/max(d²)] using Bernstein and tail bounds.

    The variable here is y=K/top. The normalized determinant is det(C)/K^4.
    The absolute tail of degree j is bounded by
    5! (25 max(d²))^j top^(j-4)/(2j)!, also after one y derivative.
    """
    order = len(series) - 1
    power = [series[k] * (-top) ** (k - 4) for k in range(4, order + 1)]
    deg = len(power) - 1
    bs = [
        sum(power[j] * F(comb(k, j), comb(deg, j)) for j in range(k + 1))
        for k in range(deg + 1)
    ]
    first = order + 1
    term = 120 * (25 * maximum) ** first * top ** (first - 4) / factorial(2 * first)
    ratio = 25 * maximum * top / ((2 * first + 1) * (2 * first + 2))
    require(2 * ratio < 1, "Increase series order")
    error = term / (1 - ratio)
    slope_error = (first - 4) * term / (1 - 2 * ratio)
    stack = [(F(0), F(1), bs)]
    roots = []
    while stack:
        a, b, control = stack.pop()
        if min(control) > error or max(control) < -error:
            continue
        slopes = [deg * (y - x) / (b - a) for x, y in zip(control, control[1:])]
        monotone = min(slopes) > slope_error or max(slopes) < -slope_error
        if monotone and min(abs(control[0]), abs(control[-1])) > error:
            if sign(control[0]) != sign(control[-1]):
                roots.append((a * top, b * top))
            continue
        require(b - a > F(1, 2**20), "Unresolved spherical root")
        left, right = bernstein_split(control)
        mid = (a + b) / 2
        stack.extend(((a, mid, left), (mid, b, right)))
    return sorted(roots)


# Fixed-point outward rounding keeps each determinant sign independently checkable.
UNIT = 1 << 72


def outward(lo, hi):
    return (
        lo.numerator * UNIT // lo.denominator,
        -((-hi.numerator * UNIT) // hi.denominator),
    )


def multiply(a, b):
    ends = [x * y for x in a for y in b]
    return min(ends) // UNIT, -((-max(ends)) // UNIT)


@cache
def entry_interval(lo, hi):
    """Return g([lo,hi]), g(x)=sum x^j/(2j)!, with outward rounding."""
    # g'(x)>0 for x>-pi², sufficient over every root window used here.
    require(lo >= -9, "Entry interval leaves monotonic range")

    def value(x):
        term = total = F(1)
        for j in range(1, 128):
            term *= x / ((2 * j - 1) * (2 * j))
            total += term
            ratio = abs(x) / ((2 * j + 1) * (2 * j + 2))
            if ratio < F(1, 2) and abs(term) * ratio < F(1, UNIT * 8):
                return total, 2 * abs(term) * ratio
        raise ValueError("Increase transcendental-series limit")

    small, smerr = value(lo)
    big, bigerr = value(hi)
    return outward(small - smerr, big + bigerr)


def gram_box(matrix, bounds):
    """Outward-rounded entries of the cosh/cos Gram, parameter z=-K."""
    a, b = bounds
    return [[entry_interval(a * v, b * v) for v in row] for row in matrix]


def minor(box, rows, cols):
    total_lo = total_hi = 0
    for perm in permutations(range(len(rows))):
        term = (UNIT, UNIT)
        for i, j in enumerate(perm):
            term = multiply(term, box[rows[i]][cols[j]])
        if perm_sign(perm) > 0:
            total_lo += term[0]
            total_hi += term[1]
        else:
            total_lo -= term[1]
            total_hi -= term[0]
    return (F(total_lo, UNIT), F(total_hi, UNIT))


def interval_sign(pair):
    return int(pair[0] > 0) - int(pair[1] < 0)


def isolate(matrix, left, right, from_flat, tolerance):
    five = list(range(5))

    def at(z):
        if not z:
            return from_flat
        value = interval_sign(minor(gram_box(matrix, (z, z)), five, five))
        require(value, "Insufficient precision for root sign")
        return value

    s = at(left)
    require(s != at(right), "Interval does not bracket a root")
    while right - left > tolerance:
        mid = (left + right) / 2
        if at(mid) == s:
            left = mid
        else:
            right = mid
    return left, right


def certify_chart(squares, held_squared=None, tolerance=F(1, 10**9)):
    """Return global curvature brackets and held-out verdicts on this geometry.

    Supply the 6x6 matrix directly, or a 5x5 matrix and an optional 6x6
    held_squared extension. Output 'curvature' is signed sectional curvature
    bounds (Fractions). 'held_minors' lists strictly signed 5x5 determinants
    containing landmark 5 which exclude an exact six-point fit at that root.
    'hemisphere' is meaningful on the spherical branch only. 'hyperbolic'
    and 'spherical' are dictionaries; 'flat' reports the anchor determinant.
    """
    tolerance = F(tolerance)
    require(tolerance > 0, "Tolerance must be positive")
    matrix = tuple(tuple(F(v) for v in row) for row in squares)
    if held_squared is not None:
        full = tuple(tuple(F(v) for v in row) for row in held_squared)
        require(
            len(full) == 6 and all(len(row) == 6 for row in full),
            "Need a 6x6 extension",
        )
        require(tuple(row[:5] for row in full[:5]) == matrix, "Five-point mismatch")
        matrix = full
    n = len(matrix)
    require(
        n in (5, 6) and all(len(row) == n for row in matrix),
        "Need five or six landmarks",
    )
    require(
        all(
            matrix[i][j] == matrix[j][i]
            and (matrix[i][j] > 0 if i != j else matrix[i][j] == 0)
            for i in range(n)
            for j in range(n)
        ),
        "Invalid squared distances",
    )
    five = tuple(row[:5] for row in matrix[:5])
    q, divisor = scaled_integer_matrix(five)
    order = 50
    coeff = coefficients(q, order)
    tail = even_tail_sign(q, order)
    signs = [sign(c) for c in coeff if c]
    require(
        coeff[:4] == [0] * 4
        and coeff[4] > 0
        and tail == signs[-1] == -1
        and sum(a != b for a, b in zip(signs, signs[1:])) == 1,
        "The hyperbolic sign-change test did not certify a unique root",
    )
    # Dividing by z^j at the first negative coefficient makes the surviving
    # positive terms decreasing and negative terms non-increasing for z>0.
    series = [F(v, divisor**j * factorial(2 * j)) for j, v in enumerate(coeff)]
    maximum = max(max(row) for row in five)
    top = F(10) / maximum  # pi² < 10; every shortest spherical arc is <= pi R.
    windows = spherical_windows(series, top, maximum)
    require(len(windows) == 1, "Expected exactly one spherical root")
    # Start away from the origin if a large monotone cell reaches the geometric limit.
    sa, sb = windows[0]
    if sb * maximum > 9:
        sb = F(9) / maximum
    unit = F(1) / maximum
    hz = unit
    while interval_sign(minor(gram_box(five, (hz, hz)), range(5), range(5))) > 0:
        hz *= 2
    intervals = {
        "spherical": isolate(five, -sb, -sa, 1, tolerance),
        "hyperbolic": isolate(five, F(0), hz, 1, tolerance),
    }
    result = {"flat": series[4]}
    for name, (a, b) in intervals.items():
        box = gram_box(matrix, (a, b))
        leader = [interval_sign(minor(box, range(k), range(k))) for k in range(1, 5)]
        sphere = name == "spherical"
        require(leader == ([1] * 4 if sphere else [1, -1, 1, -1]), "Wrong Gram inertia")
        hemisphere = None
        if sphere:
            signs = []
            for j in range(4):
                cols = list(range(4))
                cols[j] = 4
                signs.append(interval_sign(minor(box, range(4), cols)))
            require(all(signs), "Hemisphere test inconclusive")
            # Rank four; the dependence is (c0,c1,c2,c3,-1) with C_A c = v.
            hemisphere = any(s > 0 for s in signs)
        rows = []
        if n == 6:
            for four in combinations(range(5), 4):
                ix = (*four, 5)
                bounds = minor(box, ix, ix)
                if interval_sign(bounds):
                    rows.append((ix, bounds))
        result[name] = {
            "curvature": (-b, -a),
            "hemisphere": hemisphere,
            "held_minors": rows,
        }
    return result
