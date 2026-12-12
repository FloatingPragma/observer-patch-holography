"""A stationary sphere fixes its electric field at given stock charges."""

from fractions import Fraction
from itertools import product
from math import comb

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS
from ...row_29.forced_step.forced_step import sphere_chart
from ..star_source import chart


def neutral(n):
    """Uniform single slots conditioned on exact neutrality."""
    ways = [comb(n, k) * comb(n - k, 3 * k) * 3 ** (3 * k) for k in range(n // 4 + 1)]
    return sum(ways), Fraction(
        sum(12 * k * m for k, m in enumerate(ways)), n * sum(ways)
    )


def compare():
    charges = np.array(CHARGE_THIRDS[1:6])
    chart.require(list(charges) == [1, 1, 1, 0, -3], "Single slots changed")
    g, back, mask = chart.archive(1)
    result = {}
    for name, m in [("registered", mask), ("full", np.ones_like(mask))]:
        s = sphere_chart(name, "sphere", g, back, m)
        n, e, f = len(s.owners), len(s.seams), s.faces
        D = np.zeros((n, e), dtype=int)
        C = np.zeros((e, f), dtype=int)
        dual = nx.Graph()
        dual.add_nodes_from(range(f))
        for i, (a, b) in enumerate(s.seams):
            D[a, i], D[b, i] = 1, -1
            for j, z in s.sides[i]:
                C[i, j] += z
            if s.sides[i]:
                a, b = s.sides[i]
                chart.require(a[1] == -b[1], "Orientation")
                dual.add_edge(a[0], b[0])
        chart.require(
            nx.is_connected(nx.Graph(list(s.seams)))
            and nx.is_connected(dual)
            and n + f == e + 2
            and not (D @ C).any()
            and n == 80,
            "Nontrivial cycle space",
        )
        # Unique stationary field. The gauge reference is mean zero.
        G = D.T @ np.linalg.inv(D @ D.T + np.ones((n, n)) / n)
        chart.require(
            np.max(abs(D @ G - (np.eye(n) - 1 / n))) < 1e-10
            and np.max(abs(C.T @ G)) < 1e-10,
            "Stationary reconstruction",
        )
        # Separate direct enumeration on eight legal source sites with all
        # other stocks neutral. Compare every seam covariance, including bridges.
        idx = np.arange(0, n, 10)
        q = np.array(
            [row for row in product(charges, repeat=len(idx)) if sum(row) == 0]
        )
        count, var = neutral(len(idx))
        chart.require(len(q) == count, "Source count")
        src = G[:, idx]
        F = q @ src.T
        centered = src - src.mean(axis=1, keepdims=True)
        sigma = float(var) * len(idx) / (len(idx) - 1) * (centered @ centered.T)
        err = float(abs(F.T @ F / count - sigma).max())
        chart.require(
            err < 1e-10
            and np.all((F * F).sum(axis=1) + 1e-10 >= (q * q).sum(axis=1) / 6),
            "Field energy or covariance",
        )
        words, v = neutral(n)
        bank = float(v) * n / (n - 1) * (G * G).sum()
        result[name] = dict(
            owners=n,
            seams=e,
            faces=f,
            bridges=s.bridges,
            tested_sources=idx.tolist(),
            tested_words=count,
            tested_variance=str(var),
            seam_pairs=e * e,
            all_owners_words=str(words),
            all_owners_variance=str(v),
            all_owners_mean_squared_field_per_owner=float(bank / n),
            minimum_from_degree_per_owner=float(v) / 6,
        )
    return result
