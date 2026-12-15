"""Check a finite positive work reserve for suspended-field route controls."""

from math import exp, sqrt

import numpy as np


CREDIT = 64
MAX_STATIC = .13
# Fixed envelope for the independent work-register calculation.
MAX_STEPS = 680
MAX_WRITES = 29


def allowance(peak, steps, credit=CREDIT):
    """Bound the probability error of any terminal event, including refusal."""
    if not (0 <= peak <= MAX_WRITES and 0 < steps <= MAX_STEPS and credit >= 0):
        raise ValueError("Check the full command and all work displacements")
    # Ground components are positive mixtures of coherent states. All frequencies
    # are below 5/4 and the price of one transverse write is at most 1/8.
    price = (sqrt(MAX_STATIC+1/8)+sqrt(peak/8))**2
    tail = min(1., exp(.5 + 9.6*price - 2*credit))
    return dict(credit=credit, steps=steps, peak=peak, coherent_price=price,
                missed=tail, error=min(1., 2*steps*sqrt(tail)))


def switch(matrix, before, after, total):
    """Unitary completion on the accessible part of one total-energy fibre."""
    old = np.asarray(before, float)
    new = np.asarray(after, float)
    u = np.asarray(matrix, complex)
    if (u.shape != (len(new), len(old)) or min(old) < 0 or min(new) < 0
            or not np.isfinite(total) or total < 0):
        raise ValueError("Check the input and output spectra")
    keep = old <= total
    take = new <= total
    block = u[np.ix_(take, keep)]
    left, s, right = np.linalg.svd(block, full_matrices=True)
    if np.any(s > 1+1e-12):
        raise ValueError("Control is not contractive")
    root = np.sqrt(np.maximum(0., 1-s**2))

    def defect(basis):
        values = np.ones(len(basis))
        values[:len(s)] = root
        return (basis*values) @ basis.conj().T

    # First output is success. The second keeps the old setting with a flag.
    return np.block([[block, defect(left)], [defect(right.conj().T), -block.conj().T]])
