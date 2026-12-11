"""Commission the charged three-tip comparison on all three enrolled faces."""

from dataclasses import dataclass
from fractions import Fraction
import json

import numpy as np
from scipy.special import ndtr
import sympy as sp

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import path_clock as clock, six_charge as tree

REMOTE = (6886, 6887)
PAIRS = ((0, 1), (1, 2), (2, 0))


def gate(pair, swap=True):
    """Eleven comparisons including the balancing exchanges and a middle control."""
    x, y = (tree.TIPS[i] for i in PAIRS[pair])
    pad = [(tree.HUB, t) for t in tree.TIPS if t != x for _ in range(2)]
    return pad + [(tree.HUB, x), (tree.HUB, y) if swap else None, (tree.HUB, x)] + pad


@dataclass
class History:
    sign: int
    end: int
    fields: np.ndarray  # sharp transport after each material booking, before face dynamics


def difference_cost(c, left, right):
    """Exact final c4 quadratic of the difference of two compact histories."""
    if left.end != right.end or left.fields.shape != right.fields.shape:
        raise ValueError("Compare equal-duration routes with the same material ending")
    np.testing.assert_array_equal(left.fields[-1], right.fields[-1])
    delta = left.fields-right.fields
    if not np.issubdtype(delta.dtype, np.integer):
        raise ValueError("Use the compact integer representatives")
    h = Fraction(1, 3)
    if clock.H != float(h) or clock.KAPPA != 18:
        raise ValueError("The c4 normalization changed")
    c = c.astype(int)
    gram = c.T @ c
    u = np.array([Fraction(0)]*c.shape[1])
    b = u.copy()
    for f in delta:
        # Electric difference f + C u, magnetic difference b.
        b -= h*(c.T @ f + gram @ u)
        u += h*b
    return (u @ gram @ u + b @ b - h*u @ gram @ b)/36


class Aperture:
    def __init__(self):
        self.w, self.c, _ = clock.source()
        self.edges = [tuple(i-tree.PREFIX for i in edge) for edge in self.w["edges"]]
        sites = sorted(set(sum(self.edges, ())))
        d = sp.zeros(len(sites), len(self.edges))
        for k, (a, b) in enumerate(self.edges):
            d[sites.index(a), k], d[sites.index(b), k] = 1, -1
        c = sp.Matrix(self.c.astype(int))
        if d*c != sp.zeros(len(sites), 3) or d.rank() != 31:
            raise ValueError("Check enrollment and face orientation")
        harmonic = sp.Matrix.hstack(*d.col_join(c.T).nullspace())
        if harmonic.cols != 2:
            raise ValueError("Expected two additional sharp circulations")
        self.p = c*(c.T*c).inv()*c.T
        self.harmonic = harmonic*(harmonic.T*harmonic).inv()*harmonic.T
        self.axis, self.theta, self.omega = clock.axes(self.c)
        self.sites = sites
        self.d = np.array(d, int)

    def embed(self, readings):
        f = np.zeros(len(self.edges), int)
        for (i, j), reading in readings.items():
            f[self.edges.index((min(i, j), max(i, j)))] = reading if i < j else -reading
        return f

    def compact(self, labels):
        f = self.embed(tree.field(labels))
        self.check(f, labels)
        return f

    def colour_start(self, far=False):
        """Invert the seven common colour steps to arrive at the compact input."""
        branches = list(tree.colour_paths(True, far, 4))
        history = branches[0][2]
        if any(steps != history for _, _, steps in branches) or history[0] != history[-1]:
            raise ValueError("The colours left distinct or open electric histories")
        words = np.array([self.embed(row) for row in history])
        c, h = sp.Matrix(self.c.astype(int)), sp.Rational(1, 3)
        kicks = [sp.Matrix(delta) for delta in np.diff(words, axis=0)]
        target = sp.Matrix(words[0])
        e, b = target, sp.zeros(3, 1)
        for kick in reversed(kicks):
            e -= h*c*b
            b += h*c.T*e
            e -= kick
        if e-target != self.p*(e-target):
            raise ValueError("The preparation shifted a nonradiating coordinate")
        start = dict(electric_offset=list(map(str, e-target)), magnetic=list(map(str, b)))
        for kick in kicks:
            e += kick
            b -= h*c.T*e
            e += h*c*b
        if e != target or b != sp.zeros(3, 1):
            raise ValueError("Failed to restore the requested field at the strict booking")
        return words[1:], start

    def memory(self):
        """Check the finite current alphabet, a visible mode and remote reconstruction."""
        c = sp.Matrix(self.c.astype(int))
        active = [tuple(sorted((tree.TIPS[0], tree.INNER[0])))]
        active.extend(tuple(sorted((tree.HUB, x))) for x in tree.TIPS)
        if any(list(c[self.edges.index(e), 1:]) != [0, 0] for e in active):
            raise ValueError("A driven edge meets a second face")
        gram = c.T*c
        mode = sp.Matrix([1, -sp.sqrt(2), 1])
        if gram*mode != ((6+sp.sqrt(2))*mode).expand():
            raise ValueError("The first face no longer excites the tested mode")
        eye, h = sp.eye(3), sp.Rational(1, 3)
        step = (eye-h*h*gram).row_join(h*eye).col_join((-h*gram).row_join(eye))
        z = sp.Symbol("z")
        poly = sp.Poly((9*z**2-12*z+9)**2-2*z**2, z)
        limit = 2*(max(CHARGE_THIRDS)-min(CHARGE_THIRDS))
        if not poly.is_irreducible or poly.LC() <= limit:
            raise ValueError("The current alphabet no longer excludes exact cancellation")
        meter = c[self.edges.index(REMOTE), :].row_join(sp.zeros(1, 3))
        observability = sp.Matrix.vstack(*(meter*step**i for i in range(6)))
        return dict(coefficients=list(map(int, poly.all_coeffs())), kick_limit=limit,
                    remote_determinant=str(observability.det()))

    def check(self, f, labels):
        if (self.d @ f).tolist() != [CHARGE_THIRDS[labels.get(x, 0)] for x in self.sites]:
            raise ValueError("The transported sharp field changed Gauss's law")

    def stationary(self, charged, far):
        for i in range(3):
            f = sp.Matrix(self.compact(tree.word(i, charged, far)))
            yield dict(circulation=(self.c.T.astype(int) @ np.array(f, int).ravel()).tolist(),
                       nonradiating=str(f.dot(f-self.p*f)/36),
                       harmonic=str(f.dot(self.harmonic*f)/36),
                       face=str(f.dot(self.p*f)/36))

    def histories(self, charged=True, far=False, probe=(), selection="compact", reservoir=False):
        a, b, _ = tree.TIPS
        i = tree.INNER[0]
        source = tree.source(charged, far, (1, 2, 3))
        if reservoir:
            source[tree.HUB] = 4
        f0 = self.compact(source)
        correction = {"compact": sp.zeros(len(f0), 1),
                      "vacuum": self.p*sp.Matrix(f0),
                      "gradient": (self.p+self.harmonic)*sp.Matrix(f0)}[selection]
        hold, waits = (b, 5) if charged else (a, 13)
        path = [(a, i), (i, a), (a, tree.HUB), (tree.HUB, b), (a, tree.HUB), (i, a),
                (tree.HUB, hold)] + [None]*waits + [(tree.HUB, hold)] + list(probe)
        terms = repair_terms(0, 6)
        branches = [x for x in terms if x.collar == (0, -2)]
        if len(terms) != 4 or sorted(x.left for x in branches) != [4, 5]:
            raise ValueError("Expected two weak alternatives per collar")
        for term in sorted(branches, key=lambda x: x.left):
            sign = 9-2*term.left
            copies = {(x.collar, x.right, x.flux, Fraction(x.amplitude))
                      for x in terms if x.left == term.left}
            if copies != {((j, -2), 9-term.left, term.flux, Fraction(sign, 2)) for j in (0, 1)}:
                raise ValueError("The coin changed a charged history or its relative phase")
            labels, f, fields = source.copy(), f0.copy(), []
            for n, op in enumerate(path):
                if op is not None:
                    x, y = op
                    write = term if n == 0 else swap_term(labels[x], labels[y])
                    labels[x], labels[y] = write.left, write.right
                    f[self.edges.index((min(x, y), max(x, y)))] += write.flux if x < y else -write.flux
                    self.check(f, labels)
                fields.append(f.copy())
            targets = [tree.word(k, charged, far) for k in range(3)]
            for target in targets:
                target[tree.HUB] = source[tree.HUB]
            end = targets.index(labels)
            # Equal material endings must agree on every sharp coordinate,
            # including both circulations omitted by the three c4 faces.
            np.testing.assert_array_equal(f, self.compact(labels))
            means = np.asarray(fields)
            if selection != "compact":
                means = means - np.array(correction, float).ravel()
            yield History(sign, end, means)

    def evolve(self, fields):
        """Apply D(-a) R D(a) in each sharp frame, including the electric scalar."""
        transverse = fields @ self.axis
        fixed = fields - transverse @ self.axis.T
        phase = -clock.H * np.sum(fixed**2) / (2*clock.KAPPA)
        z = np.zeros(len(self.theta), complex)
        for a in transverse/np.sqrt(2*clock.KAPPA*self.omega):
            rotated = (z+a) * np.exp(-1j*self.theta)
            phase += a @ (rotated.imag-z.imag)
            z = rotated-a
        return z, phase

    def overlap(self, left, right):
        """Coherent overlap in aligned sharp frames. Material matching is separate."""
        if left.fields.shape != right.fields.shape:
            raise ValueError("The two arms must finish at equal book counts")
        z, p = self.evolve(left.fields)
        y, q = self.evolve(right.fields)
        return np.exp(-np.sum(abs(z-y)**2)/2 + 1j*(q-p+np.vdot(z, y).imag))

    def inner(self, left, right):
        """Sum paths with the two strict amplitudes, leaving selector factors outside."""
        amplitude = 0j
        for a in left:
            for b in right:
                if a.end == b.end:
                    # The common initial offset can be fractional. The integer
                    # currents have already been checked on the compact tree.
                    np.testing.assert_allclose(a.fields[-1], b.fields[-1], atol=1e-14, rtol=0)
                    amplitude += a.sign*b.sign*self.overlap(a, b)/2
        return amplitude

    def flag(self, left, right):
        """Read the coherent control, tracing all unobserved matter and field outputs."""
        amplitude = self.inner(left, right)
        return dict(minus=float((1-amplitude.real)/2),
                    quarter_turn_minus=float((1+amplitude.imag)/2),
                    visibility=float(abs(amplitude)))

    def transfer(self, paths, hub, far, idle=0):
        """One coherent selector, retaining paths on which the hub changes label."""
        if hub not in (4, 5) or idle < 0:
            raise ValueError("Expected a weak reservoir and a nonnegative wait")
        for path in paths:
            labels = tree.word(path.end, hub == 4, far)
            # Keep all three compensators when the lower is on the hub.
            if hub == 5:
                labels.update(tree.background(True, far, (1, 2, 3)))
            labels[tree.HUB] = hub
            start = self.compact(labels)
            if sum(labels[x] == hub for x in tree.TIPS) != 1:
                raise ValueError("The hub must match exactly one tip")
            for x in tree.TIPS:
                write = swap_term(hub, labels[x])
                if write.left == hub:
                    continue
                out = labels.copy()
                out[tree.HUB], out[x] = write.left, write.right
                end, = (i for i, t in enumerate(tree.TIPS) if out[t] == write.left)
                kick = self.compact(out)-start
                e = self.edges.index(tuple(sorted((tree.HUB, x))))
                if np.count_nonzero(kick) != 1 or kick[e] != (
                        write.flux if tree.HUB < x else -write.flux):
                    raise ValueError("The weak transfer does not match the registered current")
                wait = np.repeat(path.fields[-1:], idle, axis=0)
                fields = np.vstack((path.fields, wait, path.fields[-1]+kick))
                yield History(path.sign, end, fields)

    def weak_probe(self, far=False, selection="compact", prelude=None):
        """Uniform selector and hub transfer, then its reciprocal on the same records."""
        loaded = list(self.histories(far=far, selection=selection, reservoir=True))
        if prelude is not None:
            if selection != "compact":
                raise ValueError("The supplied colour control starts at the compact mean")
            loaded = [History(x.sign, x.end, np.vstack((prelude, x.fields))) for x in loaded]
        raised = list(self.transfer(loaded, 4, far))

        # Every uniform selector preparation and projection contributes amplitude 1/3.
        first = float(self.inner(raised, raised).real/9)
        returns = []
        for n in range(6):
            paths = list(self.transfer(raised, 5, far, n))
            returns.append(float(self.inner(paths, paths).real/81))
        np.testing.assert_allclose(first, (2-self.overlap(*loaded).real)/9, atol=1e-13, rtol=0)
        return dict(hub_lower=2/3, uniform_and_lower=first, aligned_doublet_weight=(4-9*first)/3,
                    static_return=(45*first-4)/81, joint_return_by_extra_wait=returns)

    def witness(self, branch, idle=0):
        """A separate copy reads the positive electric sign on the remote seam."""
        seam = self.edges.index(REMOTE)
        e, m = np.zeros(len(self.edges)), np.zeros(self.c.shape[1])
        for f in branch.fields:
            m -= clock.H * self.c.T @ (f+e)
            e += clock.H * self.c @ m
        electric = branch.fields[-1]+e
        for _ in range(idle):
            m -= clock.H * self.c.T @ electric
            electric += clock.H * self.c @ m
        energy = (electric@electric + m@m - clock.H*electric@self.c@m)/(2*clock.KAPPA)
        lam = (2*np.sin(self.theta/2)/clock.H)**2
        variance = clock.KAPPA/2*(self.axis[seam]**2 @ (lam/self.omega))
        return dict(tip=tree.TIPS[branch.end]+tree.PREFIX, mean=float(electric[seam]),
                    positive=float(ndtr(electric[seam]/np.sqrt(variance))),
                    field_excess=float(energy))

    def panel(self, charged=True, far=False, selection="compact"):
        def arm(probe=()):
            return list(self.histories(charged, far, probe, selection))

        loaded = arm()
        c = self.overlap(*loaded)
        a, b = gate(0), gate(1)
        forward, reverse = arm((a+b)*3), arm((b+a)*3)
        cycles = self.flag(forward, reverse)
        if selection == "compact":
            costs = [difference_cost(self.c, x, y) for x, y in zip(forward, reverse, strict=True)]
            cycles["difference_cost"] = list(map(float, costs))
            # A rational upper bound on exp(-Q/6) from the cubic Taylor sum.
            bounds = [1/(1+q/6+q*q/72+q**3/1296) for q in costs]
            cycles["minus_lower"] = float((1-sum(bounds)/2)/2)
            cycles["remote_positive"] = [
                [[self.witness(x, n)["positive"] for n in range(6)] for x in arm_paths]
                for arm_paths in (forward, reverse)]
        return dict(
            selection=selection, charged=charged, far=far, records=len(loaded[0].fields),
            compact_placements=list(self.stationary(charged, far)),
            after_load=[self.witness(x) for x in loaded],
            aligned_overlap=[float(c.real), float(c.imag)],
            supplied_hub_upper=self.weak_probe(far, selection) if charged else None,
            active_pair=[self.flag(arm(gate(i, False)), arm(gate(i))) for i in range(3)],
            orders=self.flag(arm(a+b), arm(b+a)),
            reverse_cycles=cycles,
        )


def run():
    aperture = Aperture()
    prelude, start = aperture.colour_start()
    return dict(run=aperture.w["run"], manifest_sha256=aperture.w["manifest_sha256"],
                receiver=[tree.PREFIX+x for x in REMOTE], memory=aperture.memory(),
                colour_preparation=start, uncorrected_colour=aperture.weak_probe(prelude=prelude),
                panels=[aperture.panel(), aperture.panel(selection="vacuum"),
                        aperture.panel(selection="gradient"), aperture.panel(far=True),
                        aperture.panel(charged=False)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
