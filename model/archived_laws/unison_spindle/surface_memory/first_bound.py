"""Bounds on the first outside reading for any background of the selected law."""

import argparse
import json
from math import ceil, log, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.special import ndtr

from ...unison_loom import connection, reader
from ..registration import split
from . import returns

H = connection.H


def budgets(geometry, grid):
    """For each contact, bound the influence at every retained corner."""
    c = geometry.incidence
    adjacency = c.T@c
    np.fill_diagonal(adjacency, 0)
    if not np.all((adjacency == 0) | (adjacency == 1)):
        raise ValueError('repeated edge')
    degree = adjacency.sum(axis=1)
    if set(degree) != {5, 6}:
        raise ValueError('different corner valences')
    np.testing.assert_array_equal(degree, c.sum(axis=0))
    # Every edge has just the two third corners of its two triangles in common.
    np.testing.assert_array_equal((adjacency@adjacency)[adjacency == 1], 2.)
    weights = (c*(6/degree))@adjacency
    senders = geometry.faces[grid.pair]
    weights[np.arange(len(weights))[:, None, None], senders] = 0.
    expected = c@((degree-3)*(6/degree)**2)
    np.testing.assert_allclose(np.sum(weights**2, axis=1), expected, atol=1.e-12, rtol=0.)
    return weights


def separation(geometry, grid, weights, ids):
    """Upper bound on half the mean separation in noise standard deviations."""
    outside, _ = geometry.regions(grid, ids)
    b = weights[ids][:, outside].sum(axis=0)
    return H**3*np.linalg.norm(connection.Y)*np.linalg.norm(b)/2


def single():
    a = sqrt(5)/54
    return dict(bound=NormalDist().cdf(a), bits=a*a/(2*log(2)),
                copies=ceil((NormalDist().inv_cdf(.90)/a)**2))


def panel(geometry, grid, records):
    weights = budgets(geometry, grid)
    limits = []
    for record in records.values():
        for group in record['groups']:
            if isinstance(group, list) and group[2]:
                ids = np.asarray(group[0])
                limits.append(separation(geometry, grid, weights, ids))
    rates = ndtr(limits)
    return dict(contacts=len(weights), groups=len(limits), average=float(rates.mean()),
                maximum=float(rates.max()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    saved = json.loads(returns.RECEIPT.read_bytes())
    # All bookings share the verified contact addresses. No field value enters.
    first = next(split.deliveries(args.root, keys=returns.KEYS, manifests=saved['manifests']))
    print(single(), panel(returns.chart(first[1]), reader.layout(first[1]), saved['records']))
