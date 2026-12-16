"""Relay a whole-chart current to Bernhard's five-site lower-position detector."""

from math import ceil, exp, log

import numpy as np

from .....openwave.row_26 import motion_reader as reader
from ..joint_price import bath


def radial_test(points, edges, band, rate, credit):
    """Translate the two radial bounds to one receiver's count difference."""
    weight = (points[edges[:, 1]]-points[edges[:, 0]])**2
    scale = float(np.bincount(edges.ravel(), np.repeat(weight, 2)).max())
    gain = float(np.linalg.norm(reader.calibration(5)[1][4, 2:]))
    factor = gain/(rate*scale)
    lost = 2*(8/8192)**2
    upper = factor*band["radial_high"]+lost
    required = factor*1.13/credit-lost
    # Require integer differences of at least 30 out of 96 for a conflict.
    cut = 30/96
    if not upper < cut < required:
        raise ValueError("The fixed threshold does not separate the counts")
    return dict(upper=upper, required=required, per_sign=96, threshold=30,
                false_alarm=exp(-96*(cut-upper)**2),
                missed=exp(-96*(required-cut)**2) if required <= 1 else None)


def arms(points, edges, turns, psi):
    """Split one input into edge records with orthogonal endpoint labels."""
    at = psi.reshape(len(points), -1)
    a, b = edges.T
    weights = np.sum((points[a]-points[b])**2, axis=1)
    sums = np.bincount(edges.ravel(), np.repeat(weights, 2), minlength=len(points))
    scale = float(max(sums))
    if not (scale > 0 and abs(np.linalg.norm(psi)-1) < 1e-10):
        raise ValueError("Check ruler and input")
    gain = np.sqrt(weights/scale)[:, None]
    left = gain*(turns @ at[a, :, None])[:, :, 0]
    right = gain*at[b]
    residual = float((1-sums/scale) @ np.sum(abs(at)**2, axis=1))
    if abs(np.linalg.norm(left)**2+np.linalg.norm(right)**2+residual-1) > 1e-10:
        raise ValueError("The arm map is not normalized")
    return left.reshape(1, -1), right.reshape(1, -1), scale


def report(points, edges, turns, psi, rate=bath.G, tolerance=.15):
    left, right, scale = arms(points, edges, turns, psi)
    # Count 5 alone determines the two-site block, including its imaginary part.
    five = reader.observe(5, left, right, 1.)
    decoded = reader.decode(five)
    forecast = []
    for count in (6, 7):
        blank, kernel = reader.calibration(count)
        prediction = blank+decoded @ kernel.T
        actual = reader.observe(count, left, right, 1.)
        forecast.append(float(np.max(abs(prediction-actual))))

    # Two opposite settings suffice for the single real component at 3028.
    r, i = reader.calibration(5)[1][4, 2:]
    gain = float(np.hypot(r, i))
    phase = (r-1j*i)/gain
    rates = reader.observe(5, np.repeat(left, 2, axis=0),
                           np.vstack([phase*right, -phase*right]), 1.)
    positive, negative = rates[:, 4]
    price = rate*scale/gain
    curvature = price*(positive-negative)
    restored = 2*rate*scale*float(decoded[0, 2])
    if abs(curvature-restored) > 1e-9 or max(forecast) > 1e-10:
        raise ValueError("Inconsistent terminal forecasts")
    # Randomly change the second sign on half the copies. All populations stay fixed.
    erased = reader.decode(rates.mean(axis=0, keepdims=True))
    np.testing.assert_allclose(erased[:, :2], decoded[:, :2], atol=1e-12, rtol=0)
    np.testing.assert_allclose(erased[:, 2:], 0, atol=1e-12, rtol=0)
    return dict(scale=scale, gain=gain, positive=float(positive), negative=float(negative),
                curvature=float(curvature), forecast=forecast, full=restored,
                per_sign=ceil(log(200)*(price/tolerance)**2))
