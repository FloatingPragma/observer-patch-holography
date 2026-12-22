"""Exact component checks in the affine null chart. No field data enter."""

from functools import cache

import sympy as sp


u, r, theta, phi = coord = sp.symbols("u r theta phi", real=True)
w, f, X, Y = [sp.Function(name)(*coord) for name in ("w", "f", "X", "Y")]
shift = sp.Matrix([X, Y])
sphere = sp.diag(1, sp.sin(theta) ** 2)
h = w**2 * sphere
indices = range(4)


def chart(lapse):
    # Build the metric from its coframe and check the candidate inverse.
    change = sp.eye(4)
    change[2:, 0] = shift
    g = change.T * sp.diag(sp.Matrix([[-lapse, 1], [1, 0]]), h) * change
    inv = sp.diag(sp.Matrix([[0, 1], [1, lapse]]), h.inv())
    inv[2:, 1] = -shift
    inv[1, 2:] = -shift.T
    assert (g * inv - sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4)
    return g, inv


@cache
def components(lapse):
    g, inv = chart(lapse)

    @cache
    def gamma(i, j, k):
        return sp.expand(
            sum(
                inv[i, m]
                * (
                    g[m, j].diff(coord[k])
                    + g[m, k].diff(coord[j])
                    - g[j, k].diff(coord[m])
                )
                for m in indices
            )
            / 2
        )

    def ricci(i, j):
        return sp.expand(
            sum(
                gamma(k, i, j).diff(coord[k])
                - gamma(k, i, k).diff(coord[j])
                + sum(
                    gamma(k, i, j) * gamma(m, k, m) - gamma(m, i, k) * gamma(k, j, m)
                    for m in indices
                )
                for k in indices
            )
        )

    return [ricci(1, j) for j in indices], sp.Matrix(
        2, 2, lambda i, j: ricci(i + 2, j + 2)
    )


delta = sp.Function("delta")(*coord)


def test_radial_and_mixed_equations():
    # Keep all four functions and their partial derivatives independent.
    result, _ = components(f)
    expansion = w.diff(r) / w
    expected = (w**4 * sphere * shift.diff(r)).diff(r) / (2 * w**2)
    assert sp.expand(result[1] + 2 * w.diff(r, 2) / w) == 0
    for a, x in enumerate((theta, phi)):
        assert sp.expand(result[a + 2] - expected[a] + expansion.diff(x)) == 0
    # Positive control. The same variation changes the remaining ru equation.
    changed, _ = components(f + delta)
    assert changed[1:] == result[1:]
    difference = changed[0] - result[0]
    assert difference != 0
    assert sp.expand(difference + delta.diff(r, 2) / 2 + expansion * delta.diff(r)) == 0


def test_angular_ricci_variation():
    # Exact finite difference at fixed w and shift, including angular
    # derivatives of both lapse functions in the component calculation.
    _, original = components(f)
    _, changed = components(f + delta)
    change = (delta * w * w.diff(r)).diff(r)
    assert (changed - original + sphere * change).applyfunc(sp.expand) == sp.zeros(2)
    assert sp.expand(sp.trace(h.inv() * (changed - original)) + 2 * change / w**2) == 0


def test_angular_stress_trace():
    # Arbitrary antisymmetric form with F_AB=0, before imposing a potential.
    g, inv = chart(f)
    a, b, c, d, e = sp.symbols("a b c d e")
    form = sp.Matrix([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, 0], [-c, -e, 0, 0]])
    raised = inv * form * inv
    stress = form * inv * form.T - g * sp.trace(form.T * raised) / 4
    assert sp.expand(sp.trace(h.inv() * stress[2:, 2:]) - raised[1, 0] ** 2) == 0


def test_mixed_maxwell_stress():
    g, inv = chart(f)
    # Radial gauge. G is an angular gradient and b depends only on u,r.
    potential = sp.Function("A")(*coord)
    b = sp.Function("b")(u, r)
    scalar = sp.Function("S")(u, theta, phi)
    G = sp.Matrix([scalar.diff(theta), scalar.diff(phi)])
    one_form = sp.Matrix([potential, 0, *(b * G)])
    derivative = one_form.jacobian(coord)
    form = derivative.T - derivative
    assert form[2, 3] == 0 and form[1, 2:] == b.diff(r) * G.T
    raised = inv * form * inv
    stress = form * inv * form.T - g * sp.trace(form.T * raised) / 4
    residual = potential.diff(r) - b.diff(r) * shift.dot(G)
    assert sp.expand(raised[1, 0] + residual) == 0
    # Check the sign even away from the proposed constraint.
    for a in (2, 3):
        assert sp.expand(stress[1, a] + residual * form[1, a]) == 0
    assert sp.expand(stress[1, 1] - b.diff(r) ** 2 * G.dot(h.inv() * G)) == 0
    impose = {potential.diff(r): b.diff(r) * shift.dot(G)}
    assert sp.expand(raised[1, 0].subs(impose)) == 0
    assert all(sp.expand(stress[1, a].subs(impose)) == 0 for a in (2, 3))

    # sqrt(-det g) on a patch with sin(theta)>0. Substituting before
    # differentiating imposes the constraint along the entire patch.
    volume = w**2 * sp.sin(theta)
    assert sp.expand(g.det() + volume**2) == 0
    divergence = (
        sum((volume * raised[i, 0].subs(impose)).diff(coord[i]) for i in indices)
        / volume
    )
    laplace = (sp.sin(theta) * scalar.diff(theta)).diff(theta) / sp.sin(
        theta
    ) + scalar.diff(phi, 2) / sp.sin(theta) ** 2
    assert sp.expand(divergence + b.diff(r) * laplace / w**2) == 0


def test_shear_free_front():
    # Setting U and all its derivatives to zero leaves no trace-free part
    # even for angle-dependent w and f. A shift O(s^11) can first contribute
    # at order s^9, since Ricci has at most two derivatives.
    _, angular = components(f)
    diagonal = angular.subs({X: 0, Y: 0}).doit()
    traceless = diagonal - sphere * sp.trace(sphere.inv() * diagonal) / 2
    assert traceless.applyfunc(sp.expand) == sp.zeros(2)
    # At the first nonzero order the field is dr wedge G on flat space.
    a, b, d = sp.symbols("a b d", real=True)
    g, inv = chart(1)
    g, inv = (m.subs({X: 0, Y: 0}) for m in (g, inv))
    form = sp.Matrix([[0, 0, 0, 0], [0, 0, a, b], [0, -a, 0, 0], [0, -b, 0, 0]])
    product = form * inv * form.T
    stress = product - g * sp.trace(form.T * inv * form * inv) / 4
    tilt = stress[2:, 2:]
    v = sp.Matrix([a, b])
    norm = v.dot(sphere.inv() * v)
    assert (tilt - v * v.T + sphere * norm / 2).applyfunc(sp.expand) == sp.zeros(2)
    assert sp.expand(sp.trace((sphere.inv() * tilt) ** 2) - norm**2 / 2) == 0
    # Principal second-radial contribution for an angular metric perturbation.
    # Value and first derivatives are unchanged at the evaluation point.
    dr2 = sp.zeros(4)
    dr2[2:, 2:] = sp.Matrix([[a, b], [b, d]])

    def principal(i, j):
        return sp.expand(
            sum(
                inv[k, m]
                * (
                    int(i == 1 and k == 1) * dr2[m, j]
                    + int(j == 1 and m == 1) * dr2[k, i]
                    - int(k == 1 and m == 1) * dr2[i, j]
                    - int(i == 1 and j == 1) * dr2[k, m]
                )
                / 2
                for k in indices
                for m in indices
            )
        )

    assert all(principal(i, j) == -dr2[i, j] / 2 for i in [2, 3] for j in [2, 3])
    assert sp.expand(principal(1, 1) + sp.trace(h.inv() * dr2[2:, 2:]) / 2) == 0
