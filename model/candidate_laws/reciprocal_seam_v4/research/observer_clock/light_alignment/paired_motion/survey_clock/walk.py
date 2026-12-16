"""A clock from two reflections, with held field and kinetic detector outputs."""

import numpy as np
from scipy.sparse import diags, vstack

from ..current import law, spectrum


class Clock:
    def __init__(self, data, price):
        if len(price) != len(data.reports) or min(price) <= 0 or max(price) >= np.pi/4:
            raise ValueError("Check the two-count price range")
        self.price = np.tile(price, 2)
        self.model = law.Current(data, np.zeros(len(price)))
        self.limit = 6*self.model.total
        self.s = np.sin(self.price)
        self.c = np.cos(self.price)
        self.matrix = self.operator()

    def operator(self, phase=None, separated=False):
        c = diags(self.c)
        t = self.model.operator(phase, separated)
        return (diags(self.s**2)+c @ t @ c/self.limit).tocsr()

    def outputs(self, phase=None):
        j = self.model.instrument(phase)
        return vstack((diags(self.s), j @ diags(self.c/np.sqrt(self.limit))), format="csr")

    def solve(self, audit=False):
        pair, value, residual = spectrum.solve(self.matrix)
        energy = float(np.arcsin(np.sqrt(value)))
        check = None
        if audit:
            check = spectrum.index(self.matrix, .00059)
            if (check["negative"] != 2 or check["budget"] > 2000 or
                    check["error"] > 1e-8 or value > check["cut"]-1e-5):
                raise ValueError("No spectral separation on this setting")
        return pair, dict(price=energy, firing=value, residual=residual, index=check)


def norm(u):
    return float(np.vdot(u, u).real)


def reflect(ports, v, stops):
    """Incoming arm of the product of two reflections, with all other arms retained."""
    last = v
    result = {}
    undo = ports.conj().T
    for step in range(1, max(stops)+1):
        turn = last-2*(undo @ (ports @ last))
        nxt = turn if step == 1 else 2*turn-prior
        if step in stops:
            same = float(abs(np.vdot(v, nxt))**2)
            probabilities = [same, norm(nxt)-same, 1-norm(nxt)]
            if min(probabilities) < -1e-10:
                raise ValueError("Check return probabilities")
            result[step] = dict(zip(("start", "other", "outside"), np.clip(probabilities, 0, 1)))
        prior, last = last, nxt
    return result


def voltage(model, outputs, v, panels=72):
    """Linear work drives on the held and mobile circuits. No clock price argument."""
    # The mobile voltage is solved on one Krylov vector. Verify this reduction directly.
    k = outputs[len(v):]
    current = k @ v
    d = k.conj().T @ current
    scalar = model.s**2*v
    transfer = norm(current)+float(np.vdot(v, scalar).real)
    residual = float(np.linalg.norm(d+scalar-transfer*v))
    if residual > 1e-11:
        raise ValueError("Use a full voltage solve for a nonstationary input")
    load = (v.conj()*d).real
    y0 = 1-2*model.s**2
    y = 1-2*transfer
    # t = ±sech(u) in the positive integral for the kinetic cost.
    nodes, weights = np.polynomial.legendre.leggauss(panels)
    total = 0.
    for left, right in ((0., .125), (.125, 1.), (1., 5.), (5., 40.)):
        for node, weight in zip(nodes, weights):
            u = left+(right-left)*(1+node)/2
            t = 1/np.cosh(u)
            mass = weight*(right-left)*u*t*np.tanh(u)/(2*np.pi)
            for x in (t, -t):
                total += mass*(load @ (1/(1-x*y0)))/(1-x*y)
    field = float(abs(v)**2 @ model.price)
    return dict(field=field, motion=float(total), work=float(field+total),
                residual=residual, firing=transfer, hold=float(np.vdot(v, scalar).real),
                kinetic=norm(current))


def gradient(model, data, pair, firing):
    """Bound a fresh mixed phase command by the three quadratic responses."""
    v = pair[:, 0]
    x = np.tile(data.positions, (2, 1))
    u = v[:, None]*x
    tensor = 2*(u.conj().T @ (model.matrix @ u-firing*u)).real
    tensor = (tensor+tensor.T)/2
    direction = np.array([2/np.sqrt(3), 1., 2.])/8
    peak = float(direction @ tensor @ direction)/2
    entries = model.matrix.tocoo()
    i, j = entries.row, entries.col
    dot = x @ direction
    error = float(abs(v[i]*entries.data*v[j]) @ ((dot[i]-dot[j])**4)/24)
    spread = 2*float(np.linalg.norm(model.matrix @ v-firing*v))*float(max(abs(dot))**2)
    return dict(tensor=tensor.tolist(), prediction=[firing+peak-error-spread,
                                                   firing+peak+error+spread])


def received(outputs, data, v):
    pitch = np.array([2/np.sqrt(3), 1., 2.])/8
    dot = np.tile(data.optics @ pitch, 2)
    return [norm(outputs @ (np.exp(sign*1j*dot)*v)) for sign in (-1, 1)]
