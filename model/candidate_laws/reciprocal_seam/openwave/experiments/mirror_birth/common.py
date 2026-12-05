"""Shared exact objects for the mirror comparison of one native strict birth (row 25, Reciprocal Seam).

Imported by the other Python scripts of this folder. Run alone, from the RER root, it prints a self-check:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/common.py

Every operation of the law is taken from the registered code:
  frames            model/experiments/joined_seam/current_epoch.py   oriented_cell_frames, probe_blades, PAULI
  strict write      model/candidate_laws/reciprocal_seam/electric.py repair_terms (calls joined_seam/replay.py)
  booked exchange   model/candidate_laws/reciprocal_seam/electric.py swap_term
  face step         model/candidate_laws/reciprocal_seam/electric.py ElectricField.step (solve_maps.py, part F)
  port relabellings model/executable_model/carrier.py                automorphisms(CELL_SEAMS)
The port projectors P_p, Q_p, the generator H_p = P_p - Q_p and the turn pulse(p, t) = exp(i t H_p) are
transcribed from model/candidate_laws/reciprocal_seam/coupled/make_tables.py, lines 16 to 31, into exact
arithmetic; `float_replica()` repeats those lines in floats and `self_check()` compares the two.

Exact arithmetic: real numbers in K_R = Q(s, sqrt3), s = sqrt((5 - sqrt5)/2) = |w| (the length of a column of the
conjugate frame), as elements of SymPy's algebraic field; complex numbers as pairs over K_R (class Cx).
sqrt5 = 5 - 2 s^2, |v| = sqrt5 / s. An element is zero exactly when its canonical polynomial is zero.
"""
import sys

sys.dont_write_bytecode = True          # never write __pycache__ into a repository

import os
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
if not (ROOT / "model/candidate_laws/reciprocal_seam/electric.py").exists():
    raise SystemExit("Set RER_ROOT to the checkout of the research repository.")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))

import result_file  # noqa: E402
from result_file import RELEASE, compact, digest, write  # noqa: E402,F401

import mpmath  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from sympy.polys.polyclasses import ANP  # noqa: E402

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term  # noqa: E402,F401
from model.executable_model.carrier import CELL_SEAMS, automorphisms  # noqa: E402
from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames, probe_blades  # noqa: E402,F401

LAW = "model/candidate_laws/reciprocal_seam/electric.py"
STRICT_WRITE = "model/experiments/joined_seam/replay.py"
CARRIER = "model/executable_model/carrier.py"
FRAMES = "model/experiments/joined_seam/current_epoch.py"
PULSE_SOURCE = "model/candidate_laws/reciprocal_seam/coupled/make_tables.py"
SPEC = "model/candidate_laws/reciprocal_seam/SPEC.md"
MANIFEST = "model/candidate_laws/reciprocal_seam/runs/manifest.json"

VACANT, UP, DOWN, DOUBLE = 0, 4, 5, 6          # stock labels of the registered alphabet (electric.py, replay.py)
CU, CD = 3, 4                                  # the two weak levels inside the five-level code
S5 = sp.sqrt(5)

# ------------------------------------------------------------------ exact numbers

S_EXPR = sp.sqrt((5 - S5) / 2)
KR = sp.QQ.algebraic_field(S_EXPR, sp.sqrt(3))
SK = KR.from_sympy(S_EXPR)                     # s = |w|
T3 = KR.from_sympy(sp.sqrt(3))
R5 = 5 - 2 * SK * SK                           # sqrt5
assert R5 * R5 == KR.convert(5) and SK ** 4 - 5 * SK ** 2 + 5 == KR.zero and T3 * T3 == KR.convert(3)
INV_W = KR.one / SK                            # 1/|w|
INV_V = SK / R5                                # 1/|v|, since |v| |w| = sqrt5
mpmath.mp.dps = 50
_THETA = mpmath.mpf(sp.N(KR.ext.as_expr(), 60))


def kr(value):
    """A rational, an integer or a SymPy number a + b sqrt5 as an element of K_R."""
    if isinstance(value, ANP):
        return value
    if isinstance(value, int):
        return KR.convert(value)
    if isinstance(value, Fraction):
        return KR.convert(value.numerator) / value.denominator
    value = sp.nsimplify(sp.expand(value))
    poly = sp.Poly(value, S5) if value.has(S5) else None
    if poly is None:
        value = sp.Rational(value)
        return KR.convert(int(value.p)) / int(value.q)
    out = KR.zero
    for (power,), coeff in poly.terms():
        coeff = sp.Rational(coeff)
        out = out + (KR.convert(int(coeff.p)) / int(coeff.q)) * R5 ** power
    return out


def fl(a):
    """Float value of an element of K_R (50-digit Horner evaluation at the primitive element)."""
    acc = mpmath.mpf(0)
    for c in a.to_list():
        acc = acc * _THETA + mpmath.mpf(int(c.numerator)) / mpmath.mpf(int(c.denominator))
    return float(acc)


# K_R has the rational basis {1, sqrt5, h+, h-} x {1, sqrt3} with the two port heights
# h+ = sqrt((5 + sqrt5)/10) = 1/|w| = 0.850651 and h- = sqrt((5 - sqrt5)/10) = |w|/sqrt5 = 0.525731.
H_PLUS, H_MINUS = INV_W, SK / R5
assert H_PLUS * H_PLUS == (5 + R5) / 10 and H_MINUS * H_MINUS == (5 - R5) / 10
_BASIS_NAMES = ("", "sqrt5", "h+", "h-", "sqrt3", "sqrt15", "sqrt3 h+", "sqrt3 h-")
_BASIS_ELEMENTS = (KR.one, R5, H_PLUS, H_MINUS, T3, T3 * R5, T3 * H_PLUS, T3 * H_MINUS)


def _vector(a):
    coeffs = [sp.Rational(int(c.numerator), int(c.denominator)) for c in a.to_list()]
    return [sp.Integer(0)] * (8 - len(coeffs)) + coeffs


_TO_BASIS = sp.Matrix([_vector(b) for b in _BASIS_ELEMENTS]).T.inv()


def coordinates(a):
    """Rational coordinates of an element of K_R in the basis {1, sqrt5, h+, h-} x {1, sqrt3}."""
    return list(_TO_BASIS * sp.Matrix(_vector(a)))


def show(a):
    """Exact closed form, e.g. '1/2 - 1/4 h+' with h+ = sqrt((5 + sqrt5)/10), h- = sqrt((5 - sqrt5)/10)."""
    parts = []
    for c, name in zip(coordinates(a), _BASIS_NAMES):
        if c != 0:
            body = str(abs(c)) if not name else (name if abs(c) == 1 else f"{abs(c)} {name}")
            parts.append(("- " if c < 0 else "+ ") + body)
    text = " ".join(parts) if parts else "0"
    return text[2:] if text.startswith("+ ") else ("-" + text[2:] if text.startswith("- ") else text)


class Cx:
    """Complex number re + i im with re, im in K_R."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = kr(re), kr(im)

    def __add__(self, o):
        o = cx(o)
        return Cx(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = cx(o)
        return Cx(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return cx(o) - self

    def __neg__(self):
        return Cx(-self.re, -self.im)

    def __mul__(self, o):
        o = cx(o)
        if not o.im:
            return Cx(self.re * o.re, self.im * o.re)
        if not self.im:
            return Cx(self.re * o.re, self.re * o.im)
        return Cx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def conj(self):
        return Cx(self.re, -self.im)

    def is_zero(self):
        return not self.re and not self.im

    def __eq__(self, o):
        return (self - cx(o)).is_zero()

    def __hash__(self):
        return hash((self.re, self.im))

    def __complex__(self):
        return complex(fl(self.re), fl(self.im))

    def abs2(self):
        return self.re * self.re + self.im * self.im


def cx(value):
    if isinstance(value, Cx):
        return value
    if isinstance(value, (int, Fraction, ANP)):
        return Cx(value)
    value = sp.sympify(value)
    return Cx(sp.re(value), sp.im(value))


ZERO, ONE, IM = Cx(0), Cx(1), Cx(0, 1)

# ------------------------------------------------------------------ small exact matrices (nested lists of Cx)


def zeros(n, m=None):
    return [[ZERO for _ in range(m or n)] for _ in range(n)]


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def mat(rows):
    return [[cx(x) for x in row] for row in rows]


def mm(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b)) if not a[i][k].is_zero() and not b[k][j].is_zero()),
                 ZERO) for j in range(len(b[0]))] for i in range(len(a))]


def madd(a, b, sign=1):
    return [[a[i][j] + sign * b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def mscale(c, a):
    c = cx(c)
    return [[c * x for x in row] for row in a]


def dag(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def mconj(a):
    return [[x.conj() for x in row] for row in a]


def meq(a, b):
    return all(a[i][j] == b[i][j] for i in range(len(a)) for j in range(len(a[0])))


def block(c, w):
    """Five-level code matrix from its colour block (3 x 3) and its weak block (2 x 2)."""
    out = zeros(5)
    for i in range(3):
        for j in range(3):
            out[i][j] = c[i][j]
    for i in range(2):
        for j in range(2):
            out[3 + i][3 + j] = w[i][j]
    return out


def to_complex(a):
    return np.array([[complex(x) for x in row] for row in a])


# ------------------------------------------------------------------ frames, projectors, generators, turns

V_SYM, W_SYM = oriented_cell_frames()          # registered: 3 x 12, columns = ports; slow frame and conjugate frame
PAULI_CX = [mat(m.tolist()) for m in PAULI]


def _unit(frame, inverse_length):
    return [[kr(frame[i, p]) * inverse_length for i in range(3)] for p in range(12)]


VHAT, WHAT = _unit(V_SYM, INV_V), _unit(W_SYM, INV_W)     # unit frame vectors per port
for _vec in VHAT + WHAT:
    assert sum((x * x for x in _vec), KR.zero) == KR.one


def colour_projector(v):
    """P = (I - v v^T - i [v]x) / 2 for a unit vector v (make_tables.py, lines 22 to 25)."""
    x, y, z = v
    cross = [[KR.zero, -z, y], [z, KR.zero, -x], [-y, x, KR.zero]]
    return [[Cx(((KR.one if i == j else KR.zero) - v[i] * v[j]) / 2, -cross[i][j] / 2) for j in range(3)]
            for i in range(3)]


def weak_projector(w):
    """Q = (I + w.sigma) / 2 for a unit vector w (make_tables.py, line 26)."""
    out = mscale(Fraction(1, 2), eye(2))
    for c, pauli in zip(w, PAULI_CX):
        out = madd(out, mscale(Cx(c / 2), pauli))
    return out


def law_frames(exchange=False, conjugate=False):
    """Projectors (P_p, Q_p) of the twelve ports.

    exchange=True  : the changed law that exchanges the roles of the two Galois-conjugate frames (colour from the
                     5 + sqrt5 frame, weak from the 5 - sqrt5 frame); alphabet, routing and port symmetry are kept.
    conjugate=True : the law with complex-conjugate projectors (opposite turn sense)."""
    colour, weak = (WHAT, VHAT) if exchange else (VHAT, WHAT)
    out = []
    for p in range(12):
        P, Q = colour_projector(colour[p]), weak_projector(weak[p])
        out.append((mconj(P), mconj(Q)) if conjugate else (P, Q))
    return out


PROJ = law_frames()


def generator(p, proj=None):
    """H_p = P_p - Q_p on the five-level code (specification, step 4)."""
    P, Q = (proj or PROJ)[p]
    return block(P, mscale(-1, Q))


def phase(angle):
    """(cos, sin) in K_R for the angles used here."""
    table = {"pi/6": (T3 / 2, KR.one / 2), "-pi/6": (T3 / 2, -KR.one / 2), "pi": (-KR.one, KR.zero),
             "-pi": (-KR.one, KR.zero), "pi/2": (KR.zero, KR.one), "0": (KR.one, KR.zero),
             "2pi/5": ((R5 - 1) / 4, (R5 / SK) / 2), "-2pi/5": ((R5 - 1) / 4, -(R5 / SK) / 2)}
    c, s = table[angle]
    assert c * c + s * s == KR.one
    return c, s


def pulse(p, angle, proj=None):
    """pulse(p, t) = I + (e^{it} - 1) P_p + (e^{-it} - 1) Q_p (make_tables.py, lines 28 to 30): colour and weak
    blocks of exp(i t H_p)."""
    P, Q = (proj or PROJ)[p]
    c, s = phase(angle)
    colour = madd(eye(3), mscale(Cx(c - 1, s), P))
    weak = madd(eye(2), mscale(Cx(c - 1, -s), Q))
    return colour, weak


def float_replica():
    """The lines of coupled/make_tables.py that build the projectors, `pulse` and `H`, in floats."""
    real, other = (np.array(x.evalf(), dtype=float).T for x in oriented_cell_frames())
    real /= np.linalg.norm(real, axis=1)[:, None]
    other /= np.linalg.norm(other, axis=1)[:, None]
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
    projectors = []
    for v, w in zip(real, other, strict=True):
        x, y, z = v
        cr = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        p = np.zeros((5, 5), complex)
        q = p.copy()
        p[:3, :3] = (np.eye(3) - np.outer(v, v) - 1j * cr) / 2
        q[3:, 3:] = (np.eye(2) + np.einsum('i,ijk->jk', w, pauli)) / 2
        projectors.append((p, q))

    def pulse_f(p, t):
        P, Q = projectors[p]
        return np.eye(5) + np.expm1(1j * t) * P + np.expm1(-1j * t) * Q
    H = np.array([p - q for p, q in projectors])
    return real, other, H, pulse_f


# ------------------------------------------------------------------ port relabellings

PORT_MAPS = [tuple(g) for g in automorphisms(CELL_SEAMS)]            # registered: all 120 seam-graph automorphisms
_BASIS = (0, 1, 5)
_VINV = sp.Matrix.hstack(*(V_SYM[:, p] for p in _BASIS)).inv()


def frame_matrix(g):
    """The 3 x 3 matrix S over Q(sqrt5) with S v_p = v_g(p) for all ports; its Galois conjugate S' acts on w."""
    S = (sp.Matrix.hstack(*(V_SYM[:, g[p]] for p in _BASIS)) * _VINV).applyfunc(sp.radsimp).applyfunc(sp.expand)
    Sc = S.xreplace({S5: -S5})
    for p in range(12):
        assert (S * V_SYM[:, p] - V_SYM[:, g[p]]).applyfunc(sp.expand) == sp.zeros(3, 1)
        assert (Sc * W_SYM[:, p] - W_SYM[:, g[p]]).applyfunc(sp.expand) == sp.zeros(3, 1)
    det = sp.expand(S.det())
    assert det in (1, -1) and (S * S.T).applyfunc(sp.expand) == sp.eye(3)
    return S, Sc, int(det)


OPPOSITE = [next(q for q in range(12) if (V_SYM[:, p] + V_SYM[:, q]).applyfunc(sp.expand) == sp.zeros(3, 1))
            for p in range(12)]
MIRROR_X = (0, 7, 4, 3, 2, 10, 9, 1, 8, 6, 5, 11)      # fixes ports 0, 3, 8, 11 (frame plane x = 0)
MIRROR_Y = (11, 4, 7, 8, 1, 5, 6, 2, 3, 9, 10, 0)      # fixes ports 5, 6, 9, 10 (frame plane y = 0)
INVERSION = tuple(OPPOSITE)                            # [3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8]
HALF_TURN_Z = tuple(MIRROR_X[MIRROR_Y[p]] for p in range(12))


def fixed_ports(g):
    return [p for p in range(12) if g[p] == p]


# ------------------------------------------------------------------ result files

def header(inputs, seed=None, local=()):
    """Header of a result file (result_file.py), with the digest of this module among the inputs."""
    return result_file.header(inputs, seed, ("common.py", *local))


# ------------------------------------------------------------------ self-check

def self_check():
    real, other, H, pulse_f = float_replica()
    worst = 0.0
    for p in range(12):
        worst = max(worst, float(np.max(abs(to_complex(generator(p)) - H[p]))))
        for name, t in (("pi/6", np.pi / 6), ("-pi/6", -np.pi / 6), ("pi", np.pi), ("2pi/5", 2 * np.pi / 5)):
            worst = max(worst, float(np.max(abs(to_complex(block(*pulse(p, name))) - pulse_f(p, t)))))
        P, Q = PROJ[p]
        assert meq(mm(P, P), P) and meq(mm(Q, Q), Q) and meq(dag(P), P) and meq(dag(Q), Q)
        Hp = generator(p)
        assert meq(mm(Hp, mm(Hp, Hp)), Hp)                      # spectrum inside {1, 0, -1}
        colour, weak = pulse(p, "pi/6")
        assert meq(mm(colour, dag(colour)), eye(3)) and meq(mm(weak, dag(weak)), eye(2))
    assert worst < 1e-12, worst
    kinds = {1: 0, -1: 0}
    for g in PORT_MAPS:
        kinds[frame_matrix(g)[2]] += 1
        assert all(g[OPPOSITE[p]] == OPPOSITE[g[p]] for p in range(12))     # antipodes go to antipodes
    assert kinds == {1: 60, -1: 60}
    for g in (MIRROR_X, MIRROR_Y, INVERSION):
        assert g in PORT_MAPS and frame_matrix(g)[2] == -1
    assert HALF_TURN_Z in PORT_MAPS and frame_matrix(HALF_TURN_Z)[2] == 1
    assert INVERSION == (3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8)
    return {"exact_generators_and_turns_against_make_tables_float_replica": worst,
            "port_maps": 120, "proper": kinds[1], "improper": kinds[-1],
            "weak_heights_z_p": [round(fl(WHAT[p][2]), 12) for p in range(12)]}


if __name__ == "__main__":
    print(compact(self_check()))
