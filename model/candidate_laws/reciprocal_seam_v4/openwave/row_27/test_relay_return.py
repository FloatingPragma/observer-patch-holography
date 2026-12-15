"""Two independent signed mirrors. Keep the unclosed face and its couplings symbolic."""

from fractions import Fraction
from itertools import product
import json

import sympy as sp

from . import fork_light, shared_light
from ..row_26 import colour_ruler


def test_same_preparations_and_apertures():
    ray = shared_light.report()
    assert ray["manifest_sha256"] == colour_ruler.reg.DIGEST
    assert colour_ruler.IDS == [
        ray["emitter"],
        fork_light.FORK[3],
        shared_light.H,
        shared_light.I_HOME,
    ]
    for p, s in [(1 / 6, 1 / 4), (1 / 3, 1 / 3), (1 / 2, 5 / 12)]:
        measured = colour_ruler.survey(colour_ruler.invariant(p), colour_ruler.ports())
        for key in ("local_active_odd", "from_remote_comparisons"):
            assert abs(measured[key] - s) < 1e-13
    assert ray["first"] == [Fraction(1, 3), Fraction(1, 48), Fraction(-17, 48)]


def test_independent_mirror_tags():
    # Signed launch at G3. At the next two returns, mirror-dependent terms
    # at G only require the F,C,U principal block. All matter is held.
    data = json.loads(fork_light.OUT.read_bytes())
    chart = fork_light.cached(data["ports"])
    rays = shared_light.readout(chart)
    g = sp.Matrix([1, -1, 0])
    h8, h2, i8 = map(sp.Matrix, rays["signed_apertures_F_center_U"])
    assert i8 == -g and h8 + h2 == g
    assert i8 * i8.T == g * g.T  # identical local kick at G at every step
    u, a0, a1, a2 = sp.symbols("u a0 a1 a2")
    d = sp.diag(*[sp.Rational(1, a) for a in data["area_FHXY"][:2]], u) / 3
    lap = sp.Matrix(data["laplacian_FHXY"])[:2, :2]
    lap = lap.row_join(sp.Matrix([a0, a1])).col_join(sp.Matrix([[a0, a1, a2]]))
    step = 2 * sp.eye(3) - d * lap / 3
    q1 = d * g
    q2 = step * q1
    assert i8.dot(q2) == rays["predicted_I_second"]

    def returns(arm, a, b, skip=False):
        # First two mirror operations. Subtract mirror-off at G. The third
        # kick is after reception and drops out. q1 is unaffected.
        x = a * arm * arm.T
        y = b * i8 * i8.T
        dq2 = d * (x if skip else x + y) * q1
        dq3 = step * dq2 + d * (x + y) * (q2 + dq2)
        return g.dot(dq2), g.dot(dq3).expand()

    for arm, pilot, mixed in [(h8, 256, 17), (h2, 1, sp.Rational(17, 256))]:
        for skip in (False, True):
            echoes = {
                (a, b): returns(arm, a, b, skip) for a, b in product((-1, 1), repeat=2)
            }
            for (a, b), (early, _) in echoes.items():
                assert 2304 * early == pilot * a + (0 if skip else 289 * b)
            joint = sum(a * b * v for (a, b), (_, v) in echoes.items()) / 4
            assert 216 * joint == (sp.Rational(mixed, 2) if skip else mixed)
            if not skip:
                h = returns(arm, 1, 0)[0]
                i = returns(arm, 0, 1)[0]
                assert g.dot(q1) * joint == 2 * h * i
    assert returns(h8, 0, 1, True) == (0, sp.Rational(17 * 403, 48 * 864))


def test_separate_sign_means():
    error = Fraction(1, 20000)
    # H2 is the weaker control, both the leading return and the product
    # comparison survive. Skipping the first I kick halves the product.
    assert 2 * error < Fraction(17, 2 * 55296) < Fraction(1, 2304)
    for h in (256, 1):
        means = sorted(
            Fraction(a * h + b * 289, 2304) for a, b in product((-1, 1), repeat=2)
        )
        assert (
            min(y - x for x, y in zip(means[:-1], means[1:], strict=True)) > 2 * error
        )
