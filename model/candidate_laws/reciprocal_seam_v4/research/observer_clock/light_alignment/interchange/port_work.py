"""Infer a junction metric from delayed reports and compare four charge bills."""

import json
from math import comb

import numpy as np

from ..joint_price import bath
from ..pair_source import loops, pulse
from . import fork


def late(n):
    """Extrapolate the comparison at release from n later reports."""
    if n < 1:
        raise ValueError("Need later readings")
    catalan = comb(2*n, n)//(n+1)
    weights = [(-1)**(k+1)*(comb(2*n, n-k)-comb(2*n, n-k-1) if k < n else 1)
               for k in range(1, n+1)]
    if sum(weights) != catalan or sum(map(abs, weights)) != n*catalan:
        raise ValueError("Incorrect extrapolation")
    return np.array([v/catalan for v in weights]), (4/3)**n/catalan


def forecast(reports):
    """Reconstruct both work forms without the release sample or the chart."""
    n = len(reports)
    weights, bias = late(n)
    paid = weights.copy()
    for m in range(1, n):
        coeff = 1/((2*m+1)*(m+1))
        paid += coeff*weights
        paid[:m] -= coeff*late(m)[0]
    return (np.tensordot(weights, reports, axes=1),
            np.tensordot(paid, reports, axes=1),
            dict(invariant=bias, sharp=2*bias+1/(2*3**n), gain=float(abs(paid).sum())))


def train(chart, columns, stops):
    """Release sharp writes with no initial flux. Read only positive lags."""
    curl, area = pulse.faces(chart)
    field = columns.copy()
    flux = np.zeros((chart.faces, columns.shape[1]))
    inward = (loops.H*curl.T).tocsr()
    outward = (loops.H*curl).tocsr()
    rows = []
    for _ in range(stops):
        flux -= inward @ field
        field += outward @ (flux/area[:, None])
        rows.append(columns.T @ field / bath.J**2)
    return np.stack(rows)


def readout(metric):
    """Predict the contrast and propagate a two-state memory separately."""
    if metric.shape != (3, 3) or min(metric.diagonal()) <= 0:
        raise ValueError("Need three resolved prices")
    bills = metric.diagonal()
    gram = (metric+metric.T)/(2*np.sqrt(np.outer(bills, bills)))
    values, axes = np.linalg.eigh(gram)
    if values[0] < -1e-12:
        raise ValueError("Inconsistent prices")
    # Ignore numerical null directions. Basis and signs cannot change the port.
    rows = axes*np.sqrt(np.where(values < 1e-13, 0., values))
    a, b, c = np.einsum("ab,bij->aij", rows, fork.AXES)
    contrast = (fork.I-np.linalg.matrix_power(c @ b @ a, 2))/2
    expected = np.linalg.det(gram)
    np.testing.assert_allclose(contrast.conj().T @ contrast, expected*fork.I, atol=1e-12, rtol=0)
    return dict(probability=float(np.clip(expected, 0., 1.)),
                defect=float(np.linalg.norm(gram-np.eye(3), 2)),
                memory=float(np.linalg.norm(contrast.conj().T @ contrast)/np.sqrt(2)))


ROUTES = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1],
                   [1, -1, 0], [1, 0, -1], [0, 1, -1]])


def prices(ref, selected, forecast_matrix):
    """Send each route directly from blank, with all contacts held after launch."""
    writes = ref.gradient[:, selected] @ ROUTES.T
    counts = (ref.alpha[:, selected] @ ROUTES.T)**2
    held = bath.CHI*np.sum(writes**2, axis=0)
    paid = held+ref.theta @ counts
    lifted = held+(ref.theta+2*np.pi) @ counts
    prediction = np.diag(ROUTES @ forecast_matrix @ ROUTES.T)
    gram = np.diag(paid[:3])
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), 3):
        gram[i, j] = gram[j, i] = (paid[i]+paid[j]-paid[k])/2
    return dict(reference=paid.tolist(), alternate=lifted.tolist(), predicted=prediction.tolist(),
                discrepancy=float(abs(prediction-paid).max()), measured=readout(gram))


def setup():
    chart, d, _ = loops.geometry()
    homes = [x for link in bath.LINKS for x in link]
    settings, writes = [], []
    for i, home in enumerate(homes):
        peers = sorted(y if x == home else x for x, y in chart.seams if home in (x, y))
        if len(peers) != 3:
            raise ValueError("Need the complete trivalent junction")
        settings.append((home, peers))
        for peer in peers:
            writes.append(loops.route(chart, {(home, peer): bath.J*(1 if i < 2 else -1)}))
    inputs = np.column_stack(writes).astype(float)
    return chart, settings, bath.project(chart, d, inputs)


def scan(n=30, prepared=None):
    chart, settings, ref = setup() if prepared is None else prepared
    inputs = ref.columns
    static = bath.CHI*ref.gradient.T @ ref.gradient
    moving = ref.alpha.T @ (ref.theta[:, None]*ref.alpha)
    free = ref.alpha.T @ (np.sin(ref.theta[:, None])*ref.alpha)
    reports = train(chart, inputs, n)
    recovered, paid, bounds = forecast(reports)
    unit = bath.CHI*bath.J**2
    curl, _ = pulse.faces(chart)
    rows = []
    for i, (home, peers) in enumerate(settings):
        selected = slice(3*i, 3*i+3)
        common = inputs[:, selected].sum(axis=1)
        if np.any(curl.T @ common):
            raise ValueError("The sum has a moving component")
        remote = [j for j in range(inputs.shape[1])
                  if not np.any(inputs[:, j]*common)]
        signal = reports[:, remote, selected]
        readings = dict(static=static, moving=moving, sharp=static+moving,
                        invariant=static+free, delayed=unit*recovered, forecast=unit*paid)
        rows.append(dict(home=home, peers=peers,
                         routes=prices(ref, selected, unit*paid[selected, selected]),
                         remote_common=float(abs(signal.sum(axis=2)).max()),
                         remote_single=float(abs(signal).max()),
                         **{name: readout(matrix[selected, selected])
                            for name, matrix in readings.items()}))
    return dict(manifest_sha256=bath.source.waves.step.PIN, stops=n,
                bounds=bounds, results=rows)


if __name__ == "__main__":
    print(json.dumps(scan(), indent=2, allow_nan=False))
