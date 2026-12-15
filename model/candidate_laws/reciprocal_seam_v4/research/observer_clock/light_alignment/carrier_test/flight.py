"""Fresh Level 4 releases with one local phase and a full-space remainder."""

from dataclasses import dataclass

import numpy as np

from ..joint_price import bath, ground, meters, supplier
from . import rest


def forecast(line):
    """Two lower bounds from a common held vacuum, without propagating a field."""
    release = supplier.release(line)
    low = release["root"][0]
    b = line.booking
    d = b.shift[:, 1]-b.shift[:, 0]
    force = b.theta*d
    beta2 = (b.static[1]-b.static[0]+force @ d)**2 + force @ force
    # Integrated tip amplitudes until count two, with and without a reversal.
    if line.g != bath.G or not np.isclose(2*line.g, np.pi/2):
        raise ValueError("The reference transfer needs two counts at pi/4")
    scale = np.array([1., 2*(1-np.cos(line.g))])/line.g
    miss = beta2*scale**2 + np.sqrt((1-meters.weight(line, True))/low)
    return low*np.maximum(0., 1-miss)


@dataclass(frozen=True)
class Wave:
    """Root-marked branch, retaining the probability of the mark in the norm."""
    state: np.ndarray
    error: float

    def phase(self, factor):
        if not np.isclose(abs(factor), 1., atol=1e-14, rtol=0):
            raise ValueError("The phase must preserve the branch weight")
        return Wave(self.state*np.array([factor, 1])[:, None], self.error)

    def report(self, address):
        x = self.state[address]
        return float(np.vdot(x, x).real)

    def tolerance(self):
        return float(self.error*(2*np.linalg.norm(self.state)+self.error))

    def exchange(self):
        return 2*np.vdot(*self.state)


class Contact:
    """Project the generator only. Include both discarded sectors at every step."""

    def __init__(self, line):
        b, q = line.booking, line.frame
        if len(line.state) != 2:
            raise ValueError("One moving charge required")
        self.ops, self.top = ground.lowering(q.shape[1], line.cap)
        self.matrix = ground.matrix(b, line.g, q, self.ops)
        h = bath.cost(b)[1]
        omega = b.theta[:, None]*q
        self.c = q.T @ h
        leak = omega-q @ (q.T @ omega)
        force = h-q @ self.c
        self.outside = [np.linalg.qr(np.column_stack((leak, v)), mode="r")
                        for v in force.T]
        self.raise_cost = [sum(w*a[:, self.top:] for w, a in zip(row, self.ops, strict=True))
                           for row in self.c.T]

    def leak(self, state):
        """Norm of the generator component orthogonal to the projected basis."""
        lower = [(a @ state.T).T for a in self.ops]
        stack = np.stack([*lower, state], axis=1)
        total = 0.
        for i, x in enumerate(state):
            y = x[self.top:]
            total += (np.linalg.norm(self.outside[i] @ stack[i])**2
                      + np.linalg.norm(self.c[:, i])**2*np.linalg.norm(y)**2
                      + np.linalg.norm(self.raise_cost[i] @ y)**2)
        return float(np.sqrt(total))

    def count(self, wave, parts=4, degree=14):
        """Integrate the residual of each polynomial against the exact unitary."""
        if min(parts, degree) < 1:
            raise ValueError("Empty polynomial or interval partition")
        value, error = wave.state, wave.error
        for _ in range(parts):
            term = value
            for k in range(1, degree+2):
                error += self.leak(term)/(k*parts)
                term = (-1j/(k*parts))*(self.matrix @ term.ravel()).reshape(value.shape)
                if k <= degree:
                    value = value+term
            error += np.linalg.norm(term)
        return Wave(value, float(error))


def route(line, seed):
    """Compare the marked launch and a weak phase on the original line."""
    step = Contact(line)
    start = line.state.astype(complex)
    start[1] = 0.
    first = step.count(Wave(start, np.sqrt(2)*line.angle))
    plain = step.count(first)
    echo = step.count(first.phase(-1))
    # Forgetting which position was marked removes the cross term.
    mixed = (plain.report(1)+echo.report(1))/2
    phase_work = 2*line.g*first.exchange().real
    mark_work = 2*line.g*(line.state[0] @ line.state[1])
    return dict(purchase=supplier.bank(line), mark=supplier.release(line)["root"],
                weak=rest.replay(line, first, seed),
                first_tip=first.report(1), first_radius=first.tolerance(),
                arrivals=[plain.report(1), echo.report(0)],
                radius=max(plain.tolerance(), echo.tolerance()), dephased_tip=mixed,
                mark_work=[float(mark_work), float(2*line.g*line.angle)],
                phase_work=[float(phase_work), 2*line.g*first.tolerance()])
