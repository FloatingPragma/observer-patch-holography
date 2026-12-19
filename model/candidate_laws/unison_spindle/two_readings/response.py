"""Read the two real reports and test the dimension of their response across lags."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import chi2

from ...chime import ports
from ...unison_loom import reader
from ..registration import split
from .panel import WIDTH


@dataclass(frozen=True)
class Circuits:
    # Each row follows one ring in its reporting orientation.
    turn: csr_matrix
    remote: csr_matrix

    def sources(self, contrasts):
        x = self.turn.dot(contrasts.T).T
        square = x*x
        return np.stack([(square-1)/np.sqrt(2.), (square**2-6*square+3)/np.sqrt(24.)], axis=-1)

    def distant(self, local):
        return np.stack([self.remote.dot(a.T).T for a in np.moveaxis(local, -1, 0)], axis=-1)


def circuits(grid):
    c = np.zeros((grid.corners, len(grid.port)))
    for corners, ids, backwards in grid.rings:
        word = grid.port[ids]
        if (ids.shape[1] not in (5, 6) or not np.isin(word, [0, 1, 5]).all()
                or np.any(word == np.roll(word, 1, axis=1))):
            raise ValueError('outside the certified port words')
        c[corners[:, None], ids] = 1-2*backwards
    if not np.all(abs(c).sum(axis=0) == 2):
        raise ValueError('a contact needs two rings')
    adjacency = abs(c)@abs(c).T
    counts = np.diag(adjacency).copy()
    if not np.isin(counts, [5, 6]).all() or np.any(adjacency-np.diag(counts) > 1):
        raise ValueError('outside the certified circuit overlaps')
    remote = (adjacency@adjacency > 0) & (adjacency == 0)
    if not remote.any(axis=1).all():
        raise ValueError('missing distance-two sites')
    return Circuits(csr_matrix(c/np.sqrt(counts[:, None])),
                    csr_matrix(remote/remote.sum(axis=1, keepdims=True)))


def first_product(grid, z):
    """Real traces before any force. This calibration alone gets the full first contrast."""
    links = reader.pulses(ports.H[grid.port], z)
    values = np.empty((grid.corners, 2))
    for corners, ids, backwards in grid.rings:
        v = links[ids]
        v[backwards] = reader.adjoint(v[backwards])
        word = v[:, 0]
        for j in range(1, v.shape[1]):
            word = v[:, j]@word
        d = np.diagonal(word, axis1=1, axis2=2).real
        values[corners] = np.column_stack((d[:, :3].sum(axis=1), d[:, 3:].sum(axis=1)))
    return values


def inputs(tape):
    """Only take the first comparisons and the first eight pairs of real answers."""
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12.)
    y = tape['rate'][:WIDTH, :, ::2].copy()
    if len(y) != WIDTH or not np.all(np.isfinite(z)) or not np.all(np.isfinite(y)):
        raise ValueError('missing measurements')
    return z, y


def read(root, keys, pins):
    used, omitted = [], {}
    starts, traces, predicted = [], [], []
    for key, info, tape, _, _ in split.deliveries(root, keys=keys, manifests=pins):
        if info['passes'] < WIDTH:
            omitted[key] = info['passes']
            continue
        if not used:
            faces = info['faces']
            grid = reader.layout(info)
        if info['faces'] != faces or info['level'] != 2:
            raise ValueError('different corner addresses')
        z, y = inputs(tape)
        predicted.append(first_product(grid, z))
        starts.append(z)
        traces.append(y)
        used.append(key)
    if not used:
        raise ValueError('no complete windows')
    return circuits(grid), np.stack(starts), np.stack(traces), np.stack(predicted), omitted


def columns(x):
    """Center at each target across starts. Keep distinct corners in separate rows."""
    return (x-x.mean(axis=0)).reshape(-1, 2)


def whiten(x):
    gram = x.T@x
    if np.linalg.matrix_rank(gram) < 2:
        return None
    return np.linalg.cholesky(gram)


def projection(x, lower, readings):
    """Q = X L^(-T), where X^T X = L L^T. Leave the outcomes uncentered."""
    return np.linalg.solve(lower, x.T@readings.reshape(-1, 2))/np.sqrt(3.)


def rank_test(table, limit):
    """Upper bound by projecting away the noisy columns spanning the true row space."""
    if limit not in (1, 2) or limit >= min(table.shape):
        raise ValueError('incompatible rank limit')
    singular = np.linalg.svd(table, compute_uv=False)
    score = float(singular[limit:]@singular[limit:])
    df = (table.shape[0]-limit)*(table.shape[1]-limit)
    return dict(singular=singular.tolist(), score=score, df=df, tail=float(chi2.sf(score, df)))


def one_response(table):
    # For one two-by-two matrix use the original two-degree test in the plan.
    values = np.linalg.svd(table, compute_uv=False)
    score = float(values[-1]**2)
    return dict(singular=values.tolist(), score=score, df=2, tail=float(chi2.sf(score, 2)))


def compare(raw, readings, first, *, distant):
    x = columns(raw)
    lower = whiten(x)
    if lower is None:
        return dict(status='deficient')
    matrices = np.stack([projection(x, lower, y) for y in np.swapaxes(readings, 0, 1)])
    expected = projection(x, lower, first)
    error = float(np.sum((matrices[0]-expected)**2))
    late = matrices[3:8].sum(axis=0)/np.sqrt(5.)
    result = dict(status='graded', scale=lower.tolist(), projections=matrices.tolist(),
                  expected=expected.tolist(), first_error=error, first_tail=float(chi2.sf(error, 4)),
                  late=one_response(late))
    if not distant:
        result.update(single={str(t):one_response(matrices[t]) for t in (0, 1, 5)},
                      common=rank_test(matrices.reshape(WIDTH, 4), 2))
    return result


def strength(source, target):
    x = columns(source)
    lower = whiten(x)
    if lower is None:
        return 0.
    return float(np.sum(projection(x, lower, target)**2))


def fixed_signs(layout, z, y, draws=1999):
    """Redraw comparison magnitudes under the null. The outcomes never change."""
    target = y[:, 3:8].sum(axis=1)/np.sqrt(5.)
    rng = np.random.default_rng(51973)

    def scores(a):
        u = layout.sources(a)
        return np.array([strength(u, target), strength(layout.distant(u), target)])

    observed = scores(z)
    greater = np.ones(2, dtype=int)
    for _ in range(draws):
        redraw = np.copysign(rng.standard_normal(z.shape), z)
        greater += scores(redraw) >= observed
    return dict(observed=observed.tolist(), at_least=greater.tolist(),
                total=draws+1, tail=(greater/(draws+1)).tolist())
