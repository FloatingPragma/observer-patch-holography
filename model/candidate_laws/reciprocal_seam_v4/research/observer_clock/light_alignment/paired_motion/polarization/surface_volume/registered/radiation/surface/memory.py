"""Reproduce the layered electric record using just a surface and a memory kernel."""

from collections import defaultdict
from fractions import Fraction as F

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg

from .. import read
from . import plate


def symbol(side):
    """Horizontal triangular Laplacian in the two surface wave numbers."""
    u = 2*np.pi*np.fft.fftfreq(side)
    return 2*(3-np.cos(u[:, None])-np.cos(u)-np.cos(u[:, None]-u))


def tail(g, rate, depth):
    """Map the inner surface to its next neighbour with a periodic or infinite depth."""
    if rate <= 0 or (depth is not None and depth < 4):
        raise ValueError("Check probe and return depth")
    q = np.exp(-2*np.arcsinh(np.sqrt(g+4*rate/3)/2))
    if depth is None:
        return q
    return (q+q**(depth-3))/(1+q**(depth-2))


def kernel(g, stops, depth):
    """Causal expansion at the observer's first write, indexed by lag."""
    if stops < 1 or (depth is not None and depth < 4):
        raise ValueError("Check stops and return depth")
    q = np.zeros((stops+1, *g.shape))
    q[1] = 1/12
    for t in range(1, stops):
        conv = np.einsum("ijk,ijk->jk", q[1:t], q[t-1:0:-1])
        q[t+1] = ((22-g)*q[t]-12*q[t-1]+conv)/12
    if depth is None or depth-3 > stops:
        return q

    # q^m starts at lag m. Eliminate the returning copy by series division.
    power = q.copy()
    for m in range(2, depth-2):
        prev, power = power, np.zeros_like(q)
        for t in range(m, stops+1):
            power[t] = np.einsum("ijk,ijk->jk", prev[1:t], q[t-1:0:-1])
    denom = np.zeros_like(q)
    result = q+power
    for t in range(1, stops+1):
        denom[t] = np.einsum("ijk,ijk->jk", power[1:t], q[t-1:0:-1])
        result[t] -= np.einsum("ijk,ijk->jk", denom[1:t], result[t-1:0:-1])
    return result


class Reader:
    """One triangular chart and the record on its exposed side. No depth index."""

    def __init__(self, patch, side):
        self.sheet = plate.extend(patch, side)
        self.n = len(self.sheet.area)
        self.g = symbol(side)
        self.open = np.ones_like(self.g)
        for x, y in patch.points:
            self.open[x+side//2, y+side//2] = 0
        self.area = self.sheet.area+self.fold(self.open)/3
        self.outer = (7+self.open)/6

    def fold(self, u):
        return np.bincount(self.sheet.group, weights=u.ravel())

    def action(self, a, b, delayed):
        diff = self.open*(a[self.sheet.group].reshape(self.g.shape)-b)
        x = self.sheet.lap @ a+2*self.fold(diff)
        y = np.fft.ifft2(self.g*np.fft.fft2(b)).real+b-diff-delayed
        return x, y

    def solve(self, rate, depth=None):
        """Compute the 2 by 2 signed resolvent from two arrays of surface size."""
        mult = tail(self.g, rate, depth)
        size = self.n+self.g.size

        def apply(u):
            a, b = u[:self.n], u[self.n:].reshape(self.g.shape)
            x, y = self.action(a, b, np.fft.ifft2(mult*np.fft.fft2(b)).real)
            return np.r_[x+rate*self.area*a, 2*(y+rate*self.outer*b).ravel()]

        op = LinearOperator((size, size), matvec=apply, dtype=float)
        response = np.zeros((2, 2))
        for k in range(2):
            rhs = np.r_[self.sheet.current[:, k], np.zeros(self.g.size)]
            u, status = cg(op, rhs, rtol=2e-13, maxiter=3000)
            if status or np.linalg.norm(apply(u)-rhs) > 2e-11:
                raise ValueError("Check surface resolvent")
            response[:, k] = self.sheet.current.T @ u[:self.n]
        return response

    def histories(self, stops, depth=None):
        """Simulate both impulses with the same causal filter. Time is a write count."""
        weights = kernel(self.g, stops, depth)
        result = np.zeros((stops+1, 2, 2))
        result[0] = np.eye(2)
        for k in range(2):
            past = np.zeros_like(weights, dtype=complex)
            a, b = self.sheet.current[:, k]/self.area, np.zeros_like(self.g)
            old, before = np.zeros_like(a), np.zeros_like(b)
            for t in range(1, stops+1):
                result[t, :, k] = result[t-1, :, k]-self.sheet.current.T @ a/9
                past[t] = np.fft.fft2(b)
                lag = np.einsum("ijk,ijk->jk", weights[1:t], past[t-1:0:-1])
                x, y = self.action(a, b, np.fft.ifft2(lag).real)
                a, old = 2*a-old-x/(9*self.area), a
                b, before = 2*b-before-y/(9*self.outer), b
        return result

    def slope(self, rate, depth=None):
        m = (self.solve(rate, depth)-self.solve(2*rate, depth))/rate
        return {key: float(sign @ m @ sign) for key, sign in read.LOAD.items()}

    def first_echo(self, sign, depth):
        """Find the first nonzero winding signal using exact central-sheet arithmetic."""
        if depth < 4:
            raise ValueError("Check return depth")
        exposed = self.fold(self.open).astype(int)
        areas = (3*self.sheet.area).astype(int)+exposed
        lap = self.sheet.lap
        r = (self.sheet.current @ sign).astype(int)
        prev = {}
        a = {x: F(int(3*r[x]), int(areas[x])) for x in np.flatnonzero(r)}
        for t in range(1, self.n+1):
            contact = sum(int(exposed[x])*u**2 for x, u in a.items())
            if contact:
                # b begins one write after the first exposed central value.
                return 2*(t+1)+depth-3, -2*contact/(81*12**(depth-1))
            new = defaultdict(F, {x: -u for x, u in prev.items()})
            for x, u in a.items():
                new[x] += 2*u
                for k in range(lap.indptr[x], lap.indptr[x+1]):
                    y = lap.indices[k]
                    new[y] -= int(lap.data[k])*u/(3*int(areas[y]))
            prev, a = a, {x: u for x, u in new.items() if u}
        raise ValueError("The chosen source cannot reach the exposed surface")


def distinguish(patch):
    """First rounded record separating two depth choices at the stated tolerance."""
    from . import returns

    measured = returns.histories(plate.extend(patch, 32, volume=True), 180)
    forecast = Reader(patch, 32).histories(180)
    output = {}
    for key, sign in read.LOAD.items():
        record = np.round(sign @ measured @ sign, 8)
        error = abs(record-sign @ forecast @ sign)
        separated = np.flatnonzero(error > 2e-8)
        if not len(separated):
            raise ValueError("Depths tied at this resolution")
        output[key] = (int(separated[0]), float(error.max()))
    return output


if __name__ == "__main__":
    source = plate.apparatus()[2]
    reader = Reader(source, 32)
    for label, direction in read.LOAD.items():
        stop, value = reader.first_echo(direction, 32)
        print(label, stop, float(value))
    for length in (32, 64, None):
        print(length, reader.slope(1/256, length))
    print(distinguish(source))
