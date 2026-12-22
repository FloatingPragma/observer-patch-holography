"""Weak phase comparisons along the same live links as the opposed triplets."""

from functools import partial
from pathlib import Path
import sys
import numpy as np
from . import law
from ..unison_return_field.replay import release
from ..unison_tally.meters import Watches, require

LAW = "Opposed triplets, conserved channel test"
EPS = 1 / 2048.0
WIDTH = 40
PANELS = {"sectors": [(1, 63192), (2, 81193)], "fresh": [(1, 84192), (2, 85193)]}


def settings(panel):
    return [
        dict(level=l, seed=s, arm=h + "-" + a)
        for l, s in PANELS[panel]
        for a in ("opening", "single")
        for h in ("plus", "minus", "phase")
    ]


def adj(x):
    return x.conj().swapaxes(-2, -1)


def unit(x):
    n = np.linalg.norm(x, axis=1, keepdims=True)
    return np.divide(x, n, out=np.zeros_like(x), where=n > 0)


def reported(x):
    return (np.rint(x.real * 1e6) + 1j * np.rint(x.imag * 1e6)) / 1e6


def generators(f, g, n, b, z):
    # f and g each hold two directions at two ends, with the ends first.
    # No power reading or target enters the control.
    f, g = reported(f), reported(g)
    aligned = unit(f)[:, :, None] * unit(g).conj()[:, None, :]
    block = np.zeros_like(aligned)
    for k in ([0, 2], [1, 3]):
        block[:, np.array(k)[:, None], k] = (
            unit(f[:, k])[:, :, None] * unit(g[:, k]).conj()[:, None, :]
        )
    # The same two by two comparison on both copies of the input.
    fr = f.reshape(-1, 2, 2)
    gr = g.reshape(-1, 2, 2)
    left, _, right = np.linalg.svd(fr @ adj(gr))
    comp = left @ right
    common = np.zeros_like(block)
    for k in ([0, 2], [1, 3]):
        common[:, np.array(k)[:, None], k] = comp
    V = np.stack([common, block, aligned], axis=1)
    eye = np.broadcast_to(np.eye(2), (len(z), 2, 2))
    empty = np.zeros_like(eye)
    # Maps from incoming u,v to the two lists u,x and y,v.
    F = np.block([[eye, empty], [n * z[:, None, None] * eye, -1j * b * eye]]) / np.sqrt(
        2.0
    )
    G = np.block(
        [[-1j * b * eye, n * z.conj()[:, None, None] * eye], [empty, eye]]
    ) / np.sqrt(2.0)
    t = adj(F)[:, None] @ V @ G[:, None]
    return t + adj(t)


def probe(B, p, reverse):
    # Three settings by two signs.
    h, W = np.linalg.eigh(B)
    require(np.max(abs(h)) < 1.0 + 1e-10, "bounded")
    shift = -1j * EPS * np.array([1, -1.0])
    out = W @ (np.exp(h[:, :, :, None] * shift) * (adj(W) @ p))
    if reverse:
        q = p.copy()
        term = p.copy()
        for k in range(1, 6):
            term = (B @ term) * (shift / k)
            q += term
        require(np.max(abs(out - q)) < 1e-10, "independent exponential")
    return out


class Instrument(law.Pair):
    def __init__(self, info, name, arm, check, ends):
        h, a = arm.split("-")
        require(a in ("opening", "single"), "arm")
        super().__init__(info, name, a, check, ends, "paired")
        self.r /= np.sqrt(2.0)
        self.l = {"plus": 1.0, "minus": -1.0, "phase": 1j}[h] * self.r
        self.watches = Watches(info, 1, check, WIDTH)
        self.width = WIDTH

    def contact(self, sent, old, rt, lt):
        self.powers = [abs(t[:, :, 0]) ** 2 for t in (sent, old, rt, lt)]
        peer = (self.near, self.back)
        aa = sent[:, :, 0]
        bb = old[:, :, 0]
        self.area = abs(aa * aa[peer] - bb * bb[peer])
        if self.watches.index < 2:
            self.ray_r = np.repeat(rt, 6, axis=2)
            self.ray_l = np.repeat(law.compare(lt), 6, axis=2)
            return
        i, j, a, b = self.left, self.right, self.a, self.b

        def ix(t):
            return t[i, a, 0]

        def jx(t):
            return t[j, b, 0]

        f = np.column_stack([ix(sent), ix(old), jx(rt), jx(lt)])
        g = np.column_stack([ix(lt), ix(rt), jx(old), jx(sent)])
        n = float(self.turn[0].real)
        beta = -float(self.turn[0].imag)
        z = self.before[j, b]
        B = generators(f, g, n, beta, z)
        if self.check:
            inlets = np.column_stack([f[:, :2], g[:, 2:]])
            rate = np.einsum("ei,ehij,ej->eh", inlets.conj(), B, inlets).real

            def optimum(f, g):
                return np.sum((f * unit(reported(f)).conj()), axis=1).conj() * np.sum(
                    g * unit(reported(g)).conj(), axis=1
                )

            fac = reported(f).reshape(-1, 2, 2) @ adj(reported(g).reshape(-1, 2, 2))
            # Recheck the optimum on rounded data without using the
            # singular value decomposition. The true inputs differ.
            maximum = np.sqrt((abs(fac) ** 2).sum((1, 2)) + 2 * abs(np.linalg.det(fac)))
            radius = np.sqrt(8) * 0.5001e-6
            margin = radius * (
                np.linalg.norm(f, axis=1) + np.linalg.norm(g, axis=1) + radius
            )
            require(
                np.max(abs(maximum - rate[:, 0]) - margin) < 1.0e-10, "common optimum"
            )
            fixed = rate[:, 0]
            sep = sum(optimum(f[:, k], g[:, k]) for k in ([0, 2], [1, 3]))
            expected = np.column_stack([fixed, sep, optimum(f, g)]).real
            require(np.max(abs(expected - rate)) < 1.0e-10, "phase derivative")
        r = law.compare(self.ray_r)
        l = self.ray_l
        p = np.stack([r[i, a], l[i, a], l[j, b], r[j, b]], axis=1)
        p = p.reshape(-1, 4, 3, 2).transpose(0, 2, 1, 3)
        dest = probe(B, p, self.check).transpose(0, 2, 1, 3).reshape(-1, 4, 6)
        u, v = dest[:, :2], dest[:, 2:]
        x = n * z[:, None, None] * u - 1j * beta * v
        y = n * z[:, None, None].conj() * v - 1j * beta * u
        if self.check:
            for k in reversed(range(len(i))):
                r[j[k], b[k]], l[j[k], b[k]] = x[k, 0], x[k, 1]
                l[i[k], a[k]], r[i[k], a[k]] = y[k, 0], y[k, 1]
        else:
            r[j, b], l[j, b] = x[:, 0], x[:, 1]
            l[i, a], r[i, a] = y[:, 0], y[:, 1]
        self.ray_r = r
        self.ray_l = law.compare(l)
        norm = (abs(r) ** 2 + abs(l) ** 2).sum((0, 1)) / 3
        require(np.max(abs(norm - self.counter.sum())) < 1e-8, "probe norm")

    def record(self, u, e):
        lab, display = self.watches.calibrate()
        self.check_charge(e)
        if self.watches.index >= 2:
            overlap = (self.r.conj() * self.ray_r + self.l.conj() * self.ray_l).sum(
                1
            ) / 3
            measured = np.rint(overlap.imag * 1.0e8)
            require(np.max(abs(measured)) < 2**31, "overload")
            lab[:, -WIDTH] = display[0]
            bank = np.column_stack(
                [law.compare(self.r)[:, :, 0], self.l[:, :, 0], self.before]
            )
            lab[:, -39:-21] = law.digit(np.column_stack([bank.real, bank.imag]))
            lab[:, -21:-18] = law.digit(self.area)
            lab[:, -18:-12] = measured.astype("<i4")
            lab[:, -12:] = law.digit(np.column_stack(self.powers))
        self.rows.append(lab)
        return lab


def trial(name, level, seed, arm, service=None, reverse=False):
    return law.simulate(
        name,
        level,
        seed,
        service,
        partial(Instrument, name=name, arm=arm, check=reverse),
    )


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
