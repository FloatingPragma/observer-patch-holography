"""A posteriori dyadic spectral residuals for the native integer generator.

Each product of the 13-bit limbs is integer-valued and its complete absolute
sum is below 2**53, so binary64 BLAS computes it exactly. Error-free TwoSum
then accumulates their power-of-two weighted contributions. The bounds assume
IEEE binary64 round-to-nearest, gradual underflow and correctly rounded basic
arithmetic. No small-gap or exact-degeneracy assumption is used.
"""

import numpy as np

EPS = np.finfo(float).eps / 2
BITS = 13
GRID = 4 * BITS


def limbs(a):
    scaled = np.rint(a * 2**GRID).astype(np.int64)
    parts = [scaled >> (3 * BITS)]
    parts += [(scaled >> (j * BITS)) & (2**BITS - 1) for j in (2, 1, 0)]
    return scaled / 2**GRID, [x.astype(float) for x in parts]


class Compensated:
    def __init__(self, shape, start=None):
        self.high = np.zeros(shape) if start is None else start.copy()
        self.low = np.zeros(shape)
        self.errors = np.zeros(shape)
        self.terms = 0

    def add(self, term):
        s = self.high + term
        b = s - self.high
        error = (self.high - (s - b)) + (term - b)
        self.low += error
        self.errors += np.abs(error)
        self.high = s
        self.terms += 1

    def norm_bound(self):
        # Relative margin dominates the n^2-term sum-of-squares and sqrt errors.
        main = float(np.linalg.norm(self.high + self.low))
        error = float(np.linalg.norm(self.errors))
        gamma = 4 * (self.terms + 2) * EPS
        return (main + gamma * error) * (1 + 1e-7) + 1e-290


def certify(twice_h, energy, vectors):
    assert np.array_equal(twice_h.data, twice_h.data.astype(np.int64))
    twice_h = twice_h.astype(np.int64)
    a, av = limbs(vectors)
    e, ev = limbs(energy)
    n = len(e)
    row = int(np.max(abs(twice_h).sum(axis=1)))
    # Every integer partial sum, under any BLAS summation order, fits exactly.
    assert n * max(float(np.max(abs(x))) for x in av) ** 2 < 2**53
    assert row * max(float(np.max(abs(x))) for x in av) < 2**53
    assert (
        max(float(np.max(abs(x))) for x in av) * max(float(np.max(abs(x))) for x in ev)
        < 2**53
    )
    gram = Compensated((n, n), -np.eye(n))
    for i in range(4):
        for j in range(i, 4):
            term = av[i].T @ av[j]
            gram.add(np.ldexp(term, -BITS * (i + j + 2)))
            if i != j:
                gram.add(np.ldexp(term.T, -BITS * (i + j + 2)))
    alpha = gram.norm_bound()
    del gram
    residual = Compensated((n, n))
    for i in range(4):
        residual.add(np.ldexp(twice_h @ av[i], -BITS * (i + 1) - 1))
        for j in range(4):
            residual.add(-np.ldexp(av[i] * ev[j], -BITS * (i + j + 2)))
    r = residual.norm_bound()
    del residual
    assert alpha < 1e-9 and r < 1e-9, (
        "Cached spectral data do not enclose this native generator"
    )
    hnorm = row / 2
    enorm = float(np.max(abs(e)))
    # Polar correction W of A: ||A-W||<=alpha. The exact H is within dH
    # of W diag(e) W*, with the norm controlled by the residual above.
    dH = r + (hnorm + enorm) * alpha
    return (
        e,
        a,
        {
            "dyadic_grid_bits": GRID,
            "orthogonality_F_upper": alpha,
            "spectral_residual_F_upper": r,
            "unitary_generator_error_upper": dH,
            "native_H_norm_upper": hnorm,
            "eigenvalue_abs_upper": enorm,
            "integer_limb_products_exact": True,
        },
    )


def reading_error(cert, window, k_norm, k_F, dimension):
    """Norm bound for the finite waiting average, separate from source uncertainty.

    Trigonometric evaluation assumes absolute complex error <=1e-13 in
    exp(i*x)*sinc(x/pi) after argument construction. The receipts retain
    this numerical-library assumption separately from the exact commutant.
    """
    alpha = cert["orthogonality_F_upper"]
    dH = cert["unitary_generator_error_upper"]
    polar = k_norm * (window * dH + alpha * (2 + alpha) ** 2)
    # Coordinate errors in energy subtraction and multiplication by T/2.
    phase_error = 8 * EPS * max(1, cert["eigenvalue_abs_upper"]) * max(1, window)
    libm = 1e-13
    # Standard dot-product forward bound, with a conservative constant for
    # complex products and the fixed four-dimensional head contraction.
    arithmetic = 256 * EPS * dimension**2 * max(1, k_norm)
    kernel = (phase_error + libm) * k_F
    return {
        "polar_and_evolution": polar,
        "kernel_evaluation": kernel,
        "matrix_arithmetic": arithmetic,
        "operator_norm_error_upper": polar + kernel + arithmetic,
        "numerical_assumptions": "IEEE binary64 basic arithmetic; absolute complex sinc/exp error<=1e-13 after argument construction",
    }
