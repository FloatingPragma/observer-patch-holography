"""One-sided phase bounds from binary signs, with no phase grid."""

from dataclasses import dataclass
from itertools import product
from math import log, sqrt

import numpy as np
from scipy.optimize import minimize

from .. import clock


def angles(stages, law):
    if law not in ("spindle", "loom"):
        raise ValueError("unrecognized law")
    theta = np.zeros(stages + 1)
    if law == "spindle":
        theta[0] = clock.LOW
        theta[-1] = clock.LOW * clock.RHO
    else:
        theta[-1] = clock.LOW
    return theta


class Spectrum:
    """Characters exp(-i index.angle) of an amplitude and their differences."""

    def __init__(self, stages):
        bits = list(product([0, 1], repeat=stages))
        self.ix = np.array([b + (0,) for b in bits] + [(0,) * stages + (1,)])
        self.i, self.j = np.triu_indices(len(self.ix), 1)
        self.freq, self.group = np.unique(
            self.ix[self.j] - self.ix[self.i], axis=0, return_inverse=True
        )
        self.group = self.group.ravel()

    def vector(self, theta):
        return np.exp(-1j * (self.ix @ theta))

    def harmonics(self, matrix):
        values = np.zeros(len(self.freq), complex)
        np.add.at(values, self.group, 2 * matrix[self.i, self.j])
        return np.r_[values.real, values.imag]

    def adjoint(self, vector):
        """Trace adjoint of harmonics on Hermitian matrices."""
        c, s = np.split(vector, 2)
        out = np.zeros((len(self.ix),) * 2, complex)
        out[self.i, self.j] = (c + 1j * s)[self.group]
        return out + out.conj().T

    def design(self, terms):
        n = len(self.freq)
        x = np.zeros((len(terms), 2 * n))
        for i, j, g in zip(self.i, self.j, self.group, strict=True):
            z = 2 * terms[:, i].conj() * terms[:, j]
            x[:, g] += z.real
            x[:, g + n] += z.imag
        return x

    def targets(self):
        for label, ix in (
            ("opening", [0]),
            ("link", range(1, self.ix.shape[1] - 2)),
            ("closing", [-2]),
        ):
            k = np.zeros(self.ix.shape[1], int)
            k[list(ix)] = 1
            (g,) = np.flatnonzero((self.freq == k).all(axis=1))
            for name, col, sign in (
                ("deficit", g, -1),
                ("sine", g + len(self.freq), 1),
                ("negative_sine", g + len(self.freq), -1),
            ):
                target = np.zeros(2 * len(self.freq))
                target[col] = sign
                yield label, name, float(name == "deficit"), target


def square(spec, metric, base, g, price):
    """Choose a positive square for power. Validity only uses its actual residual."""

    def value(x):
        b = x.view(complex).reshape(len(base), -1)
        d = g + spec.harmonics(b @ b.conj().T)
        v = metric @ d
        cost = sqrt(d @ v + 1e-24)
        projection = base.conj() @ b
        loss = price * cost + np.vdot(projection, projection).real
        gradient = 2 * (
            (price / cost) * (spec.adjoint(v) @ b) + np.outer(base, projection)
        )
        return loss, np.ascontiguousarray(gradient).view(float).ravel()

    initial = (0.05 * np.eye(len(base), dtype=complex)).view(float).ravel()
    result = minimize(
        value,
        initial,
        method="L-BFGS-B",
        jac=True,
        options=dict(ftol=1.0e-13, gtol=1.0e-9, maxiter=1500),
    )
    factor = result.x.view(complex).reshape(len(base), -1)
    if not np.isfinite(factor).all():
        raise ArithmeticError("invalid square")
    return factor


@dataclass
class Witness:
    """All fields are fixed before the measured signs enter."""

    nominal: np.ndarray
    weight: np.ndarray
    scale: float
    allowance: float
    budget: float
    residual: float
    leakage: float

    def bound(self, plus):
        if plus.shape != self.nominal.shape or plus.dtype != bool:
            raise ValueError("expected one binary outcome per setting")
        capital = np.log1p(self.scale * self.weight * (self.nominal - plus)).sum()
        if not np.isfinite(capital):
            raise ArithmeticError("invalid log capital")
        return float(self.allowance + (self.budget - capital) / self.scale)


class Design:
    def __init__(self, spec, terms, theta, alpha):
        self.spec = spec
        self.base = spec.vector(theta)
        self.budget = -log(alpha)
        phase = spec.freq @ theta
        self.ref = np.r_[np.cos(phase), np.sin(phase)]
        self.p = abs(terms @ self.base) ** 2
        if not (np.isfinite(self.p) & (self.p <= 1 + 1e-10)).all():
            raise ValueError("bad nominal probability")
        self.p = self.p.clip(0, 1)
        self.x = spec.design(terms)
        self.precision = 1 / (self.p * (1 - self.p) + 0.01)
        gram = self.x.T @ (self.precision[:, None] * self.x)
        self.metric = np.linalg.inv(gram)
        self.metric = (self.metric + self.metric.T) / 2

    def prepare(self, offset, g, tolerance):
        if tolerance < 0:
            raise ValueError("negative allowance")
        price = sqrt(2 * self.budget)
        factor = square(self.spec, self.metric, self.base, g, price)
        d = g + self.spec.harmonics(factor @ factor.conj().T)
        weight = (self.x @ (self.metric @ d)) * self.precision
        mismatch = self.x.T @ weight - d
        residual = 2 * np.hypot(*np.split(mismatch, 2)).sum()
        leakage = np.linalg.norm(self.base.conj() @ factor) ** 2
        allowance = (
            offset + g @ self.ref + leakage + residual + tolerance * abs(weight).sum()
        )
        # At either sign, every factor 1 + scale*w*(p_nom-y) must stay positive.
        variance = (weight**2) @ (self.p * (1 - self.p))
        risk = np.maximum(weight * (1 - self.p), -weight * self.p).max()
        scale = min(price / sqrt(max(variance, 1e-20)), 0.95 / max(risk, 1e-20))
        return Witness(self.p, weight, scale, allowance, self.budget, residual, leakage)
