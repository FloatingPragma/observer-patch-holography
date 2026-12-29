"""Conditional centre test of one separately addressed product at D.

Calibrate two physical commands, in one colour frame, on independent traceless
matrix probes: their conjugations must be those of A=diag(1,w,w²) and the
cyclic shift B, with w=exp(2πi/3). Within SU(3), the kernel of the action on
the traceless matrices consists precisely of scalar cube roots of one. Each
command is therefore fixed up to an irrelevant central lift. Simultaneous
conjugation of the frame changes no commutator; complex conjugation swaps the
two nonzero trialities. The installed generator tables do not measure these
commands on a D product. One must establish the same physical SU(3) action on
that product and coherent, addressed operation on one arm. T must be excluded.

Compare AB on one arm with BA on the other, then interchange the two orders.
An in-phase and quarter-turn analysis measures each complex fringe. At common
path gain c, including visibility and unknown phase, the fringes are c*a and
c*conj(a), where a=p0+p1*w+p2*w². A matched identity comparison (same commands
in the same order on both arms) measures c. The predeclared orders must share
this gain to the stated bound; calibrate target-off, a responsive standard,
reciprocal path delay, visibility and leakage/which-way records independently.

On sharp triality t the forward/reversed ratio is w^(2t) without a path-phase
reference. Balanced mixtures of both nonzero trialities can defeat that test.
With the identity comparison, Re(a)=1−3(p1+p2)/2 gives the full nonzero
fraction; a balanced, unit-visibility interferometer then has dark probability
3(p1+p2)/4 at the calibrated in-phase setting. A zero result covers all
centre-neutral representations including the colour octet. Restriction to the
one-cell exterior roster, or tests of noncentral actions, would be additional
evidence for a singlet. This calculation predicts fringes; none of its inputs
is a measured SU(3) fringe on D.
"""

from fractions import Fraction as F
from itertools import product


def clock(j, exponent, lift=0):
    return j, (exponent + j + lift) % 3


def shift(j, exponent, lift=0):
    return (j + 1) % 3, (exponent + lift) % 3


def check_commands():
    # Both are special-unitary monomial matrices: even 3-cycle and zero sum
    # of diagonal exponents. Rephasing either lift leaves AB/BA unchanged.
    assert sum(range(3)) % 3 == 0 and (3 - 1) % 2 == 0
    for j, e, clock_lift, shift_lift in product(range(3), repeat=4):
        ab = clock(*shift(j, e, shift_lift), clock_lift)
        ba = shift(*clock(j, e, clock_lift), shift_lift)
        assert ab[0] == ba[0] and (ab[1] - ba[1]) % 3 == 1
    # The two adjoint orders agree on all matrix units: the centres of
    # these *orders* are invisible even to calibrated traceless probes.
    for i, j in product(range(3), repeat=2):
        ab = [clock(*shift(s, 0)) for s in (i, j)]
        ba = [shift(*clock(s, 0)) for s in (i, j)]
        assert [x[0] for x in ab] == [x[0] for x in ba]
        assert (ab[0][1] - ab[1][1] - ba[0][1] + ba[1][1]) % 3 == 0


# Exact complex numbers x + y*w, with w²=−1−w.
ONE, OMEGA = (1, 0), (0, 1)


def mul(z, q):
    x, y = z
    u, v = q
    return x * u - y * v, x * v + y * u - y * v


def conjugate(z):
    x, y = z
    return x - y, -y


def norm2(z):
    x, y = z
    return x * x - x * y + y * y


def real(z):
    return z[0] - F(z[1], 2)


def contrast(population):
    p0, p1, p2 = population
    assert min(population) >= 0 and sum(population) == 1
    return p0 - p2, p1 - p2


def interval(forward, reverse, identity, errors, gain_floor):
    """A bounded-uncertainty interval for p1+p2 from three measured fringes.

    errors bounds each complex displacement, including any resolved mismatch
    in common path response (forward, reverse, identity). The gain floor is
    a positive lower bound on the *observed* identity-fringe magnitude. Since
    R=Re(a) lies in [-1/2,1], averaging the two measured orders and dividing
    by the measured identity changes R by at most (mean order error + identity
    error)/gain_floor. Sampled counts require their own joint confidence bound.
    """
    assert min(errors) >= 0 and gain_floor > 0 and gain_floor**2 <= norm2(identity)
    mean = tuple(F(x + y, 2) for x, y in zip(forward, reverse, strict=True))
    re_estimate = F(real(mul(mean, conjugate(identity))), norm2(identity))
    p = F(2, 3) * (1 - re_estimate)
    radius = F(2, 3) * (F(errors[0] + errors[1], 2) + errors[2]) / gain_floor
    lo, hi = max(0, p - radius), min(1, p + radius)
    assert lo <= hi, "Fringes incompatible with the stated common response and errors"
    return lo, hi


def sharp_candidates(forward, reverse, error_sum):
    """Retain sharp t if |forward−w^(2t) reverse| ≤ the two error bounds' sum.

    Distinct candidate centres differ by sqrt(3)*|measured reverse|. Thus at
    most one candidate can pass if 3*|reverse|² > 4*error_sum². Empty means
    that sharp triality plus the calibrated model cannot fit the two readings.
    """
    assert error_sum >= 0
    candidates = []
    for t, phase in enumerate((ONE, conjugate(OMEGA), OMEGA)):
        expected = mul(phase, reverse)
        residual = tuple(x - y for x, y in zip(forward, expected, strict=True))
        if norm2(residual) <= error_sum**2:
            candidates.append(t)
    assert 3 * norm2(reverse) <= 4 * error_sum**2 or len(candidates) <= 1
    return candidates


def check_fringes():
    roots = (ONE, OMEGA, conjugate(OMEGA))
    for root in roots:
        assert mul(mul(root, root), root) == ONE
    for n in range(1, 9):
        for i in range(n + 1):
            for j in range(n - i + 1):
                pop = [F(k, n) for k in (i, j, n - i - j)]
                a = contrast(pop)
                excited = sum(pop[1:])
                assert (1 - real(a)) / 2 == F(3, 4) * excited
                difference = tuple(x - y for x, y in zip(a, conjugate(a), strict=True))
                assert norm2(difference) == 3 * (pop[1] - pop[2]) ** 2
                for root in roots:
                    c = mul((F(3, 4), 0), root)
                    f, r = mul(c, a), mul(c, conjugate(a))
                    assert interval(f, r, c, (0, 0, 0), F(3, 4)) == (excited, excited)
                    # Deterministic perturbation of each comparison.
                    e = F(1, 80)
                    f1, r1, c1 = (f[0] + e, f[1]), (r[0], r[1] - e), (c[0] + e, c[1])
                    lo, hi = interval(f1, r1, c1, (e, e, e), F(7, 10))
                    assert lo <= excited <= hi
                    if a in roots:
                        # f/r = a² for a sharp sector, including unknown complex c.
                        assert f == mul(r, mul(a, a))
                        assert sharp_candidates(f1, r1, 2 * e) == [roots.index(a)]
                        assert (f == r) == (a == ONE)

    # Same full forward AND reverse fringes at opposite unknown path phase;
    # the independently measured identity distinguishes the two mixtures.
    a = contrast((0, F(1, 2), F(1, 2)))
    b = contrast((F(2, 3), F(1, 6), F(1, 6)))
    assert a == conjugate(a) == mul((-1, 0), b) == mul((-1, 0), conjugate(b))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_commands()
    check_fringes()
    print("The calibrated SU(3) command commutator is a primitive centre element.")
    print(
        "Order reversal identifies sharp triality. A matched identity also resolves the nonzero population."
    )
