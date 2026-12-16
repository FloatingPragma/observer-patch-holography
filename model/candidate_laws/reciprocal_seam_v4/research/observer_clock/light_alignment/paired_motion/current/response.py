"""Perturb only the charged transfers. Compare the signed change on the paid pair."""

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse.linalg import expm_multiply

from ...interchange.fork import AXES
from .. import clock, echo
from . import carrier, planes


FIELD = 1/256
STOP = 8


def axis(value):
    np.testing.assert_allclose(value, value.conj().T, atol=1e-10, rtol=0)
    if abs(np.trace(value)) > 1e-10:
        raise ValueError("Common price in odd response")
    return np.einsum("ab,kba->k", value, AXES).real/2


def project(model, pair, phase, separated=False):
    slope = model.operator(phase, separated, tangent=True)
    return axis(pair.conj().T @ (slope @ pair))


def paired_areas(model, points):
    """What can separate scalar phases of (X,Y-Z) and (X,Y+Z) recover?"""
    n = len(model.w)
    i, j = model.a[:n], model.b[:n]
    area = np.cross(points[i], points[j])/2
    x, y, z = points.T
    left, right = y-z, y+z
    planes = [(x[i]*s[j]-s[i]*x[j])/2 for s in (left, right)]
    np.testing.assert_allclose(np.column_stack(planes), area[:, 2:3]+area[:, 1:2]*[1, -1],
                               atol=1e-11, rtol=0)
    np.testing.assert_allclose((left[i]*right[j]-right[i]*left[j])/4, area[:, 0],
                               atol=1e-11, rtol=0)
    return area


def pulse(model, pair, energy, phase):
    """Measure signed interference against the undriven column on identical releases."""
    observed = []
    lost = []
    ref = np.exp(1j*STOP*energy)
    for sign in (-1, 1):
        field = model.operator(sign*FIELD*phase)
        output = expm_multiply(-1j*STOP*field, pair)
        returned = ref*(pair.conj().T @ output)
        lost.append(float(1-np.linalg.svd(returned, compute_uv=False)[-1]**2))
        observed.append((returned.conj().T-returned)/(2j))
    return (observed[1]-observed[0])/2, max(lost)


def finite(model, pair, energy, phase, forecast):
    observed, lost = pulse(model, pair, energy, phase)
    response = axis(observed/(FIELD*STOP))
    size = float(np.linalg.norm(forecast))
    return dict(predicted=size, actual=float(np.linalg.norm(response)),
                error=float(np.linalg.norm(response-forecast)/size),
                escape=lost, contrast=float(FIELD*STOP*(response @ forecast)/size))


def orders(odd, repeats):
    """Recombine the actual projected operators. No angular commands enter."""
    turns = []
    rates = []
    for tap in odd:
        size = float(np.linalg.norm(tap, "fro")/np.sqrt(2))
        if not 1e-8 < size < 1:
            raise ValueError("No two-state contrast")
        u = tap/size
        np.testing.assert_allclose(u.conj().T @ u, np.eye(2), rtol=0, atol=1e-8)
        turns.append(u)
        rates.append(float(np.sin((2*repeats+1)*np.arcsin(size))**2))
    x, y, z = turns
    reverse = float(np.linalg.norm(y @ z-z @ y, "fro")**2/8)
    signed = float(np.trace(x @ y @ z).imag/2)
    return dict(raw=[float(np.linalg.norm(t, "fro")**2/2) for t in odd],
                accepted=rates, repeats=repeats, reversed=reverse, handed=signed,
                unfiltered=reverse*rates[1]*rates[2],
                triple=signed*float(np.prod(rates)))


def recoil(h, pair, energy, points):
    """Evaluate the symmetric position derivative shared by the reversal partners."""
    v = pair[:, 0]
    x = np.tile(points, (2, 1))
    u = x*v[:, None]
    k = 2*(u.conj().T @ (h @ u-energy*u)).real
    k = (k+k.T)/2
    outputs = [k]
    for t in clock.STOPS:
        evolved = expm_multiply(-1j*t*h, u)*np.exp(1j*t*energy)
        raw = -2*(u.conj().T @ evolved).imag/t
        outputs.append((raw+raw.T)/2)
    return outputs


def compare(model, h, pair, price, data):
    optics = data.optics
    p = (abs(pair[:, 0].reshape(2, -1))**2).sum(axis=0)
    x = model.x-p @ model.x
    areas = paired_areas(model, x)
    use = planes.phases(data, p @ optics)
    np.testing.assert_allclose(use, areas, rtol=0, atol=1e-8)
    g = np.array([project(model, pair, f) for f in areas.T])
    # Ground changes and longitudinal phase gradients must give no projected signal.
    translated = model.area(model.x[0]) @ echo.JOINT
    movement = project(model, pair, translated)
    np.testing.assert_allclose(movement, echo.JOINT @ g, atol=1e-10, rtol=0)
    gram = g @ g.T
    sv = np.linalg.svd(g, compute_uv=False)
    finite_test = finite(model, pair, price, use @ echo.JOINT, echo.JOINT @ g)
    odd = [pulse(model, pair, price, f)[0] for f in use.T]
    comparison = orders(odd, 31 if model.wall else 255)
    tagged = carrier.comparison(data, pair, odd[1], 127 if model.wall else 2047)
    tensors = recoil(h, pair, price, optics-p @ optics)
    k = tensors[0]
    cofactor = np.linalg.det(k)*np.linalg.inv(k)
    ratios = np.sqrt(eigvalsh(4*gram, cofactor))
    # Oriented cross product of the two axes accessible with planar phases.
    commutator = np.cross(g[1], g[2])
    align = g[0] @ commutator/(np.linalg.norm(g[0])*np.linalg.norm(commutator))
    compare = np.sqrt(eigvalsh(4*gram, k @ k))
    return dict(gram=gram.tolist(), strengths=sv.tolist(), area_alignment=float(align),
                orders=comparison, tag=tagged,
                ratios=ratios.tolist(), direct=compare.tolist(), trial=finite_test,
                curvatures=[np.linalg.eigvalsh(r).tolist() for r in tensors],
                participation=float(1/(p @ p)), hold=float(p @ model.price),
                time_scale=clock.fit([float(v) for row in tensors for v in eigvalsh(row, k)]))
