"""A destination from one field history with the route and delays omitted.

All residue identities are exact. A residue is computed from a rational
reading, never taken to be a primitive detector. The finite-error reader
in tap_track.py works directly on rounded measurements.
"""

import argparse
import json
from math import gcd, lcm

import networkx as nx
import numpy as np

from . import network, registration

HERE = registration.HERE
TAPS = {1: ((0, 3), (50, 53)), 2: ((0, 3), (153, 158))}
SAVE = HERE / "tap_address.json"


def component(level, mounted=False):
    row = network.read()["levels"][level - 1]
    if mounted:
        network.archive(row, True)
    ids, ends, b, c = network.incidence(row)
    links = [tuple(map(int, p)) for p in ids[ends]]
    graph = nx.Graph(links)
    parts = nx.Graph()
    parts.add_nodes_from(graph)
    parts.add_edges_from(nx.bridges(graph))
    classes = sorted(sorted(p) for p in nx.connected_components(parts))
    return row, links, b.toarray().astype(int), c.toarray().astype(int), classes


def cofactor(m):
    """Fraction-free elimination. Solve M b = det(M) e_0 with checked residual."""
    d = len(m)
    aug = np.column_stack((m, np.eye(d, dtype=int)[:, 0])).astype(object)
    prev = 1
    for i in range(d - 1):
        pivot = aug[i, i]
        a = aug[i + 1 :, i + 1 :] * pivot - aug[i + 1 :, i : i + 1] * aug[i, i + 1 :]
        assert pivot > 0 and not (a % prev).any()
        aug[i + 1 :, i + 1 :] = a // prev
        prev = pivot
    denom = aug[-1, -2]
    b = np.zeros(d, dtype=object)
    for i in reversed(range(d)):
        b[i], rem = divmod(
            denom * aug[i, -1] - aug[i, i + 1 : d] @ b[i + 1 :], aug[i, i]
        )
        assert not rem
    np.testing.assert_array_equal(m @ b, denom * np.eye(d, dtype=object)[:, 0])
    return denom, b


def unit_solve(mat, target, modulus):
    """Solve with unit pivots only. Return the determinant modulo modulus."""
    d = len(mat)
    aug = np.column_stack((mat, target)).astype(object) % modulus
    det = 1
    for i in range(d):
        p = next((k for k in range(i, d) if gcd(aug[k, i], modulus) == 1), None)
        if p is None:
            raise ValueError("Tap lacks a unit pivot")
        if i != p:
            aug[[i, p]] = aug[[p, i]]
            det = -det
        det = det * aug[i, i] % modulus
        aug[i, i:] = aug[i, i:] * pow(aug[i, i], -1, modulus) % modulus
        aug[i + 1 :, i:] = (
            aug[i + 1 :, i:] - aug[i + 1 :, i : i + 1] * aug[i, i:]
        ) % modulus
    w = np.zeros(d, dtype=object)
    for i in reversed(range(d)):
        w[i] = (aug[i, -1] - aug[i, i + 1 : d] @ w[i + 1 :]) % modulus
    assert gcd(det, modulus) == 1 and not ((mat @ w - target) % modulus).any()
    return det, w


def denominator(corners):
    return lcm(*(3 * k // gcd(2, 3 * k) for k in corners))


def potentials(links, cochain, modulus):
    g = nx.Graph(links)
    step = dict(zip(links, cochain, strict=True))
    phi = {0: 0}
    for a, b in nx.bfs_edges(g, 0):
        v = step[a, b] if a < b else -step[b, a]
        phi[b] = (phi[a] + v) % modulus
    for (a, b), v in step.items():
        if (phi[b] - phi[a] - v) % modulus:
            raise ValueError("Nonzero circulation")
    return {str(i): int(phi[i]) for i in sorted(phi)}


def observation(c, corners, sensor, modulus):
    # A curl has sum zero. Keep faces 1..d. The omitted face is minus
    # their sum. The electric recurrence contains h² A⁻¹.
    g = np.array([2 * pow(3 * k, -1, modulus) % modulus for k in corners], dtype=object)
    m = (c.T @ c)[1:] * g
    t = (m[:, 1:] - m[:, :1]) % modulus
    y = c[sensor] * g
    y = (y[1:] - y[0]) % modulus
    rows = []
    for _ in range(len(y)):
        rows.append(y)
        y = (y @ t) % modulus
    return np.array(rows, dtype=object)


def stencil(w, m):
    # Weighted linear combination of the central second differences of
    # orders 1 through d, acting on 2d+1 consecutive electric readings.
    taps = np.zeros(2 * len(w) + 1, dtype=object)
    v = np.zeros_like(taps)
    v[len(w)] = 1
    for value in w:
        v = (2 * v - np.roll(v, 1) - np.roll(v, -1)) % m
        taps = (taps + value * v) % m
    assert sum(taps) % m == 0 and np.array_equal(taps, taps[::-1])
    return taps.tolist()


def prove(level, mounted=False):
    row, links, b, c, classes = component(level, mounted)
    m0, coeff = cofactor(c[:, 1:].T @ c[:, 1:])
    m = m0
    base = denominator(row["corners"])
    while gcd(base, m) > 1:
        m //= gcd(base, m)
    assert m > 1 and gcd(m, base) == 1
    beta = coeff % m
    cycles = c[:, 1:] @ beta
    assert not ((c.T @ cycles) % m).any()
    phi = potentials(links, cycles, m)
    np.testing.assert_array_equal(
        (b @ np.array(list(phi.values()), dtype=object) - cycles) % m, 0
    )
    # This is an equality of partitions, not just a comparison of counts.
    groups = {}
    for k, v in phi.items():
        groups.setdefault(v, []).append(int(k))
    assert sorted(groups.values()) == classes
    decoders = []
    for pair in TAPS[level]:
        obs = observation(c, row["corners"], links.index(pair), m)
        det, w = unit_solve(obs.T, beta, m)
        decoders.append(
            {
                "link": list(pair),
                "determinant_residue": det,
                "curl_weights": w.tolist(),
                "electric_weights": stencil(w, m),
            }
        )
    return {
        "level": level,
        "manifest_sha256": row["manifest_sha256"],
        "archive_sha256": row["archive_sha256"],
        "holders": len(phi),
        "links": len(links),
        "independent_faces": len(beta),
        "step_denominator": base,
        "reduced_determinant": m0,
        "modulus": m,
        "beta": beta.tolist(),
        "potential": phi,
        "classes": len(classes),
        "unique": sum(len(u) == 1 for u in classes),
        "ambiguous": [u for u in classes if len(u) > 1],
        "bits": (max(map(len, classes)) - 1).bit_length(),
        "taps": decoders,
    }


def locate(cert, tap, start, residues):
    m = cert["modulus"]
    val = (
        sum(
            a * b
            for a, b in zip(
                cert["taps"][tap]["electric_weights"], residues, strict=True
            )
        )
        % m
    )
    code = (cert["potential"][str(start)] - val) % m
    group = [int(k) for k, v in cert["potential"].items() if v == code]
    if not group:
        raise ValueError("No compatible end")
    return group


def make(mounted=False):
    return {
        "scope": "Exact arithmetic for the registered rational field step. The measured difference starts from a common field. A unit charge follows any finite sequence of booked moves and waits before the free observation interval.",
        "release": registration.RELEASE,
        "seed": registration.SEED,
        "field_sha256": registration.digest(HERE / "stationary.json.gz"),
        "levels": [prove(k, mounted) for k in (1, 2)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(make(parser.parse_args().mounted), indent=1, allow_nan=False))
