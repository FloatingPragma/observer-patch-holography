"""Infer a second position score from reciprocal electric responses."""

from fractions import Fraction
from math import isqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ..joint_price import bath
from . import camera, comparison, receiver
from .ruler import SCALE


def rotate(raw, midpoint):
    norm = np.linalg.norm(midpoint, axis=1)
    if np.any((norm == 0) & (np.linalg.norm(raw, axis=1) > 0)):
        raise ValueError("No outward axis")
    return np.cross(midpoint/np.where(norm == 0, 1, norm)[:, None], raw)


def radii(points):
    """Truncate the radial detector to one score bin."""
    return np.array([isqrt(sum(int(a)**2 for a in row)) for row in points], dtype=np.int64)


def register(survey, data, sites):
    """Take a unit-conductance gradient and check by independent pair fields."""
    a = data.edges[:, 0]
    incidence = coo_matrix((np.tile([-1, 1], len(a)),
                            (np.repeat(np.arange(len(a)), 2), data.edges.ravel())),
                           shape=(len(a), len(sites))).tocsr()
    pulse = survey.incidence[data.index].tocsr()
    straight = pulse @ survey.corners
    if np.any(incidence.T @ straight):
        raise ValueError("An unrotated pulse has divergence")
    mid = abs(pulse) @ survey.corners
    raw = straight/SCALE
    tangent = rotate(raw, mid)
    # A change of common frame, including a reflection, preserves the geometry.
    reflect = np.array([[0., 1., 0.], [1., 0., 0.], [0., 0., 1.]])
    np.testing.assert_allclose(rotate(raw @ reflect, mid @ reflect),
                               -tangent @ reflect, atol=1e-12, rtol=0)
    lap = (incidence.T @ incidence).tocsc()
    lu = splu(lap[1:, 1:].astype(float))
    voltages = np.vstack((np.zeros((1, 3)), lu.solve((incidence.T @ tangent)[1:])))
    voltages -= voltages.mean(axis=0)
    pairs = []
    # Ground at the other end of the address list. Only signed unit sources
    # enter the second solve. Compare three whole pairs against the fitted map.
    other = splu(lap[:-1, :-1].astype(float))
    for start, end in ((1207, 1197), (1430, 288), (1204, 1189)):
        i, j = sites.index(start), sites.index(end)
        load = np.zeros(len(sites))
        load[i], load[j] = -1, 1
        field = incidence @ np.r_[other.solve(load[:-1]), 0.]
        np.testing.assert_allclose(incidence.T @ field, load, atol=1e-10, rtol=0)
        estimate = field @ tangent
        np.testing.assert_allclose(estimate, voltages[j]-voltages[i], atol=1e-9, rtol=0)
        pairs.append(dict(start=start, end=end, difference=estimate.tolist()))
    points = np.rint(voltages*SCALE).astype(np.int64)
    if np.max(abs(points)) > 110*SCALE:
        raise ValueError("Check electric coordinate range")
    residual = tangent-incidence @ voltages
    factor = 6/(9*survey.area6)
    tensor = factor*(raw.T @ raw)
    # Verify a lower eigenvalue by strict row dominance in integer units.
    gram = straight.astype(object).T @ straight.astype(object)
    limit = min(2*gram.diagonal()-abs(gram).sum(axis=1))
    if (Fraction(6*int(limit), 9*survey.area6*SCALE**2) <= Fraction(113, 100)
            or abs(np.trace(tensor)-float(survey.trace)) > 1e-10):
        raise ValueError("Recheck pulse tensor")
    radial = pulse @ radii(survey.corners)/SCALE
    summary = dict(pairs=pairs, lost=float(np.sum(residual**2)/np.sum(tangent**2)),
                   pulse_radial=float(factor*(radial @ radial)), pulse=tensor.tolist(),
                   pulse_rms=float(1000*np.sqrt(18/survey.area6)),
                   charge_rms=float(np.linalg.norm(points/SCALE)/np.sqrt(len(sites))),
                   min_radius=float(radii(points).min()/SCALE))
    return points, tensor, summary


def band(points, edges, low, ticks, half):
    """Trace and radial impulse. Include every allowed field and memory input."""
    a, b = edges.T
    step = ((points[a]-points[b])**2).sum(axis=1)
    radius = radii(points)
    dr = (radius[a]-radius[b])**2
    divisor = 2 if half else 1
    h = Fraction(185 if half else 218, 1000)
    g = comparison.G_MIN/divisor
    high = comparison.G_MAX/divisor

    def bound(dist, sign, multiplier, target):
        # Bound sign*K + multiplier*(H-h) below.
        links = {}
        sums = [0]*len(low)
        for (i, j), size in zip(edges.tolist(), dist.tolist(), strict=True):
            sums[i] += size
            sums[j] += size
            gain = g*multiplier+min(-sign*g, -sign*high)*Fraction(size, SCALE**2)
            links[i, j] = int(gain*comparison.UNIT//1)
        diag = []
        for n, value in zip(sums, low, strict=True):
            price = multiplier*(Fraction(int(value), ticks)-h)
            price += min(sign*g, sign*high)*Fraction(n, SCALE**2)
            diag.append(int(price*comparison.UNIT//1))
        return sign*comparison.certify(diag, links, target)

    trace_low = bound(step, 1, 100, 4 if half else 8)
    trace_high = bound(step, -1, 240, -30 if half else -55)
    radial = bound(dr, -1, 4, -.35 if half else -.6)
    # A separate bound discards energy information and every odd sign.
    row_max = float(bath.G/divisor*np.bincount(edges.ravel(), np.repeat(dr/SCALE**2, 2)).max())
    return dict(trace_low=trace_low, trace_high=trace_high, radial_high=radial,
                radial_rows=row_max, fraction=radial/trace_low)


def control(points, tensor, data, psi, h, energy):
    """Measure all six independent entries and the response to a radial phase."""
    x = points/SCALE
    scores = x.repeat(2, axis=0)
    columns = scores*psi[:, None]
    cross = np.real(columns.conj().T @ (h @ columns-scores*(h @ psi)[:, None]))
    work = cross+cross.T
    current = np.zeros((3, 3))
    for i in range(3):
        for j in range(i+1):
            axis = np.eye(3)[i]+np.eye(3)[j]
            score = receiver.current((x @ axis)[:, None], data.edges, data.turns, psi, bath.G)
            if i == j:
                current[i, i] = score["curvature"]/4
            else:
                current[i, j] = current[j, i] = score["curvature"]
    for i in range(3):
        for j in range(i):
            current[i, j] = current[j, i] = (current[i, j]-current[i, i]-current[j, j])/2
    np.testing.assert_allclose(current, work, atol=1e-7, rtol=0)
    radial = receiver.current(radii(points)[:, None]/SCALE, data.edges, data.turns, psi, bath.G)
    trace_report = camera.report(x, data.edges, data.turns, psi)
    radial_report = camera.report(radii(points)[:, None]/SCALE, data.edges, data.turns, psi)
    if (abs(trace_report["curvature"]-np.trace(current)) > 1e-9
            or abs(radial_report["curvature"]-radial["curvature"]) > 1e-9):
        raise ValueError("Position and current disagree")
    return dict(curvature=current.tolist(), radial=radial["curvature"],
                trace_report=trace_report, radial_report=radial_report,
                trace_ratio=float(energy*np.trace(current)/np.trace(tensor)),
                relative_error=float(np.linalg.norm(energy*current-tensor)/np.linalg.norm(tensor)),
                eigenvalues=np.linalg.eigvalsh(energy*current).tolist())
