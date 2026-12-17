"""How does adding a second conducting sheet change the same observers' records?"""

import json

import numpy as np
from scipy.sparse import csc_matrix, eye, hstack
from scipy.sparse.linalg import splu

from ..pair_source import loops
from . import inverse, survey


def contrast(groups):
    chart, d, _ = loops.geometry()
    # Reinsert the grounded column. The doubled graph is symmetric in its sheets.
    sites = sorted(set().union(*(set(row).union(*row.values()) for row in groups.values())))
    addresses = {v: i for i, v in enumerate(chart.owners)}
    pins = [addresses[v] for v in sites]
    if 0 in pins:
        raise ValueError("Choose a reference outside the comparison")
    size = len(chart.owners)
    columns = np.zeros((size, len(sites)))
    columns[pins, np.arange(len(sites))] = 1.
    lap = (d.T @ d).astype(float).tocsc()
    main = splu(lap).solve(columns[1:])[np.array(pins)-1]
    full = hstack([csc_matrix(-d.sum(axis=1)), d], format="csc")
    all_sites = (full.T @ full).astype(float).tocsc()
    lifted = splu(all_sites+2*eye(size, format="csc")).solve(columns)[pins]
    return sites, main/12, (main+lifted)/24, all_sites.diagonal()[pins]


def pair_prices(kernel):
    return np.diag(kernel)[:, None]+np.diag(kernel)[None, :]-2*kernel


def compare():
    groups, _, records = survey.prepare()
    sites, bare, thick, degree = contrast(groups)
    index = {x: i for i, x in enumerate(sites)}
    thin, double = map(pair_prices, (bare, thick))
    books = {k: survey.debit(r) for k, r in records.items()}
    results = []
    for v, stars in groups.items():
        a, b = stars
        i, j = index[a], index[b]
        # A price the first and second centres can test directly.
        observed = survey.debit(records[a, b])
        if not float(observed[0]) <= thin[i, j] <= float(observed[1]):
            raise ValueError("Static control missed its debit")
        _, _, bypass = inverse.bounds(stars, books)
        # One added neighbour at each holder, conductance equal to each screen link.
        lower = 1/((degree[j]+1)**2*(degree[i]+1)*(degree[index[v]]+1))
        results.append(dict(target=v, centres=[a, b], original=thin[i, j],
                            doubled=double[i, j], fraction_ceiling=float(bypass[a, b]),
                            doubled_floor=lower))
    return results


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
