"""The second root of the twelve-port actuator, used both to vote and to remember."""

from functools import lru_cache

from flint import arb, arb_mat, ctx
import numpy as np
from scipy.linalg import expm

from ..return_vote import instrument as base
from ..return_vote.frames import move, ports, turns
from ..return_vote.law import dot, unit_axes

D = base.A0 + (1 - base.phi) * base.A1
D.setflags(write=False)
BITS = 256


def act(strengths, columns, hold):
    a = base._strengths(strengths)
    return expm(base._real(hold) * np.einsum("i,ijk->jk", a, D)) @ columns


@lru_cache(maxsize=4096)
def _expose(frame, v, setting):
    local = [v[i] for i in frame]
    pair = np.eye(13)[:, [frame.index(0), frame.index(1)]]
    columns = act(local, pair, setting - base.phi)
    return tuple(tuple(map(int, row)) for row in np.rint(base.gain * columns.T))


def expose(frame, v, setting):
    f = tuple(frame)
    if f not in turns or not all(isinstance(i, base.Integral) for i in f):
        raise ValueError("invalid chart")
    return _expose(f, base._strengths(v), base._real(setting))


@lru_cache(maxsize=24)
def command(port, sign):
    if ctx.prec != BITS:
        raise ArithmeticError("wrong precision")
    g = (1 + arb(5).sqrt()) / 2
    exact = arb_mat(base.A0[port].tolist()) + arb_mat(base.A1[port].tolist()) * (1 - g)
    return (exact * (sign * (arb(str(base.PIXEL_AREA)) - g))).exp()


def calibration():
    labels = {}
    margin = 0.5
    with ctx.workprec(BITS):
        for i in ports:
            for s in (-1, 1):
                v = s * np.eye(12)[i]
                word = expose(ports, v, base.P)
                if word in labels or any(col[-1] != s * 53 for col in word):
                    raise ValueError("indistinct or incorrect last slot")
                labels[word] = (i, s)
                step = command(i, s)
                bins = np.rint(base.gain * act(v, np.eye(13), base.P - base.phi))
                for j, k in np.ndindex(13, 13):
                    gap = arb(1) / 2 - abs(base.gain * step[j, k] - int(bins[j, k]))
                    if not gap > 0:
                        raise ArithmeticError("rounding undecided")
                    margin = min(margin, float(gap.lower()))
                if word != tuple(tuple(map(int, row)) for row in bins.T[:2]):
                    raise ValueError("readback changed")
                for f in turns:
                    if tuple(move(x, f, ports) for x in expose(f, v, base.P)) != word:
                        raise ValueError("frame changed a word")
                    if (
                        tuple(move(x, f, ports) for x in expose(f, v, base.phi))
                        != base.blank
                    ):
                        raise ValueError("silent pulse failed")
    return labels, margin


@lru_cache(maxsize=1)
def directions():
    if ctx.prec != BITS:
        raise ArithmeticError("wrong precision for the stored directions")
    axes = unit_axes()
    norm = dot(axes[0], axes[0]).sqrt()
    return tuple(tuple(q / norm for q in x) for x in axes)


def encode(u, v):
    """Odd contrast and weighted quadrupole, in the marked chart."""
    t = dot(u, v)
    root = arb(5).sqrt()

    def entry(x):
        a, b = dot(u, x), dot(v, x)
        return (a + b + root * (a * b - t / 3)) / (3 + t)

    return arb_mat([[entry(x)] for x in directions()])


def nonnegative_root(x):
    if x > 0:
        return x.sqrt()
    if x < 0 or not x.is_finite():
        raise ValueError("memory left the two-filter surface")
    # At a repeated root a signed enclosure is enough. Never drop a trial.
    return arb(0, x.upper().sqrt())


def decode(vector):
    """Recover the unordered pair by real moments. Includes the repeated-root case."""
    v = [vector[k, 0] for k in ports]
    x = directions()
    b = [sum(v[k] * x[k][i] for k in ports) / 4 for i in range(3)]
    m = (1 + nonnegative_root(1 - 4 * dot(b, b))) / 4
    if not m > 0:
        raise ArithmeticError("normalization unresolved")
    s = [h / m for h in b]

    def entry(i, j):
        moment = sum(v[k] * x[k][i] * x[k][j] for k in ports)
        ident = int(i == j)
        q = arb(ident) / 3 + arb(5).sqrt() * moment / 8
        return s[i] * s[j] + 4 * ident - 4 * q / m

    diag = [entry(i, i) for i in range(3)]
    pivot = max(range(3), key=lambda j: float(diag[j]))
    if diag[pivot] > 0:
        radius = diag[pivot].sqrt()
        d = [entry(i, pivot) / radius for i in range(3)]
    else:
        d = [arb(0, nonnegative_root(t).abs_upper()) for t in diag]
    pair = tuple(
        tuple((a + t * h) / 2 for a, h in zip(s, d, strict=True)) for t in (1, -1)
    )
    if any(
        1 not in dot(w, w) or any(not r.is_finite() or r.rad() > 1e-10 for r in w)
        for w in pair
    ):
        raise ArithmeticError("insufficient memory precision")
    return pair


@lru_cache(maxsize=2048)
def transfer(port, previous, current):
    """Enter the next local chart and apply one pulse there."""
    step = command(current.index(port), 1)
    return arb_mat([[step[i, current.index(j)] for j in previous] for i in ports])


def circulate(column, port, frames, returns):
    """The column starts and ends at the same address."""
    if len(frames) != 5 or returns < 0:
        raise ValueError("invalid pentagon route")
    hops = [transfer(port, frames[j - 1], f) for j, f in enumerate(frames)]
    last = frames[-1]
    memory = arb_mat([[column[k, 0]] for k in last])
    for _ in range(returns):
        for hop in hops:
            memory = hop * memory
    return arb_mat([[memory[last.index(k), 0]] for k in ports])


if __name__ == "__main__":
    labels, margin = calibration()
    print(len(labels), margin)
