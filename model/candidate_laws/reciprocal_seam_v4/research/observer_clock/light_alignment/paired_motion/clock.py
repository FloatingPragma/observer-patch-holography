"""Check the first moment of the paired charge at later stops."""

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply


STOPS = (1, 2, 8)


def fit(ratios):
    bottom, top = min(ratios), max(ratios)
    return dict(range=[float(bottom), float(top)], error=float((top-bottom)/(top+bottom)),
                scale=float((top+bottom)/2))


def response(h, v, points, e, k, reference, phase, pitch, direction):
    """Differentiate the two releases themselves, retaining any energy residual."""
    x = points-(v**2 @ points)
    shifted = h.copy()
    shifted.setdiag(shifted.diagonal()-e)
    start = np.column_stack((v, v[:, None]*x, phase*v, phase.conj()*v))
    ratios = list(eigvalsh(k, reference))
    table = [fit(ratios)]
    for count in STOPS:
        done = expm_multiply(-1j*count*shifted, start)
        linear = -2*x.T @ (done[:, :1].conj()*done[:, 1:4]).imag/count
        symmetric = (linear+linear.T)/2
        compare = eigvalsh(symmetric, reference)
        ratios.extend(compare)
        # Replacing the evolved carrier with v adds at most this matrix norm.
        error = 2*np.linalg.norm(x, axis=1).max()**2*np.linalg.norm(shifted @ v)
        line = -2*(v[:, None]*x).T @ done[:, 1:4].imag/count
        if np.linalg.norm(line-linear, 2) > error+1e-10:
            raise ValueError("Check stationary carrier")
        finite = x.T @ (abs(done[:, -2])**2-abs(done[:, -1])**2)/(2*pitch*count)
        relative = eigvalsh(symmetric, k)
        row = dict(**fit(ratios), at_stop=fit(compare), relative=fit(relative),
                   stationarity_error=float(error),
                   tensor=symmetric.tolist(), finite=float(direction @ finite),
                   linear=float(direction @ linear @ direction))
        table.append(row)
    return table


def propagate(lap, points, count):
    """Neutral signal weighted by the two displacements, row by row."""
    i, j = np.triu_indices(3)
    products = points[:, i]*points[:, j]
    source = np.column_stack((np.ones(len(points)), points, products))
    evolution = expm_multiply(-1j*count*lap, source).imag/count
    linear = evolution[:, 1:4]
    values = (evolution[:, 4:]+products*evolution[:, :1]
              -points[:, i]*linear[:, j]-points[:, j]*linear[:, i])
    tensor = np.empty((len(points), 3, 3))
    tensor[:, i, j] = values
    tensor[:, j, i] = values
    return tensor


def moving_reference(table, signals, v, k, uniform):
    ratios = list(table[0]["range"])
    start = table[0]["scale"]
    comparison = list(eigvalsh(k, uniform))
    for stop, signal in zip(table[1:], signals, strict=True):
        test = np.array(stop["tensor"])
        ref = np.einsum("i,ijk->jk", v*v, signal)
        if np.linalg.eigvalsh(ref).min() <= 0:
            raise ValueError("Nonpositive mean neutral reference")
        measured = eigvalsh(test, ref)
        ratios.extend(measured)
        comparison.extend(eigvalsh(test, signal.mean(axis=0)))
        stop["neutral"] = dict(**fit(ratios), reference=ref.tolist(), stop=fit(measured),
                               frozen_error=float(max(abs(measured/start-1))),
                               uniform=fit(comparison))


def coherent(table, lap, price, probabilities, points):
    """Neutral calibration from positive input amplitudes and the two voltage signs."""
    v = np.sqrt(probabilities)
    x = points-probabilities @ points
    initial = np.column_stack((v, v[:, None]*x))
    reverse = lap+diags(price.max()-price)
    forward = lap+diags(price-price.min())

    def impact(operator, count):
        state = expm_multiply(-1j*count*operator, initial)
        step = -2*x.T @ (state[:, :1].conj()*state[:, 1:]).imag/count
        return (step+step.T)/2

    for stop, count in zip(table[1:], STOPS, strict=True):
        blank = impact(lap, count)
        flipped = impact(reverse, count)
        prediction = 2*blank-flipped
        target = np.array(stop["tensor"])
        control = impact(forward, count)
        np.testing.assert_allclose(control, target, atol=1e-11, rtol=0)

        def worst(ref):
            return float(max(abs(eigvalsh(target, ref)-1)))

        stop["coherent"] = dict(plain=worst(blank), predicted=worst(prediction),
                                reversed=flipped.tolist(), blank=blank.tolist())


def common(rows):
    """Same calibration of price times response across all supplied preparations."""
    return [fit([r["price"]*y for r in rows for y in r["clock"][i]["range"]])
            for i in range(len(STOPS)+1)]
