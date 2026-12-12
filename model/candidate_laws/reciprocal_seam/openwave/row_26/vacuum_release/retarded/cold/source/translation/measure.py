"""Can an entire neutral packet translate at release? Compare two phase preparations."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....groups.release import Q, RIM, SITES, ring_pair, verify
from ....release.mesh import B, C, K, grids, propagate, window

HERE = Path(__file__).resolve().parent
# The middle word is shared. Coordinates are consecutive sites on a local rim.
WORDS = np.unique(
    [np.add(bits, j) for j in (0, 1) for bits in product(range(2), repeat=4)], axis=0
)
UNIT = np.eye(4, dtype=int)
BASE = 32
T = int(np.ceil(4.25 * BASE / C))


def density(correlation):
    """Equal conjugate phases. The switch changes only correlations across the join."""
    assert correlation in (-1, 1)
    unit = (1 + 1j * np.sqrt(3)) / 2
    amp = np.ones(len(WORDS), complex)
    amp[np.ptp(WORDS, axis=1) == 0] = 3
    odd = WORDS.sum(axis=1) % 2 == 1
    amp[odd & (WORDS.min(axis=1) == 0)] = unit
    amp[odd & (WORDS.max(axis=1) == 2)] = unit if correlation == 1 else unit.conjugate()
    return np.outer(amp, amp.conj()).real / 55


def transitions(hops):
    """Group openings by the tag and physical path, keeping all spectator choices."""
    pairs = []
    for step in range(3 - hops):
        for i in range(4):
            a, b = np.where(
                ((WORDS[:, None, :] + hops * UNIT[i]) == WORDS[None, :, :]).all(-1)
            )
            keep = WORDS[a, i] == step
            pairs.append([a[keep], b[keep]])
    return np.asarray(pairs).transpose(1, 0, 2)


ONE, TWO = transitions(1), transitions(2)


def weigh(rho, F):
    """One full-turn setting on each member versus blank. Average six orientations."""
    u, v = ONE
    z = rho[u, v].sum(axis=1).reshape(2, 4) * F
    delta = np.roll(RIM, -1, axis=0) - RIM
    # Take a kick 2π along the first lattice axis. Two of six edges are transverse.
    odds = 1.5 - np.array(
        [np.cos(k * delta[:, 0]).mean() * z.sum(axis=0) for k in (0, 2 * np.pi)]
    )
    inv = (odds[1] - odds[0]) / 8
    return odds, 1 / inv


def currents(rho, F, weights, k):
    """Initial signed currents after a small common kick, on isolated copies."""
    u, v = ONE
    d = np.repeat(np.diff(RIM[[-1, 0, 1]], axis=0), 4, axis=0)
    J = rho[u, v] * (np.tile(F * weights, 2) * (d @ k))[:, None]
    flow = np.zeros(len(WORDS))
    np.add.at(flow, u, -J)
    np.add.at(flow, v, J)
    return flow


def links(e, j, prices, rho, F, D, Y, pairs):
    """Complex coherences and derivatives per source rate. Average spectators exactly."""
    a, b = ONE
    u, v = pairs
    single = len(u) == 8
    tag = np.arange(len(u)) % 4
    site = np.arange(len(u)) // 4
    z = rho[u, v] * F[tag, None] ** (1 if single else 3)
    # With A inactive, trace over its unchanged opening populations.
    idle = np.einsum(
        "a,abp,bp->b", rho.diagonal(), np.exp(1j * T * (prices[:, u] - prices[:, v])), z
    )
    # For each activated A path, only the inactive end's spectators affect
    # the phase difference. Keep their conditional (not marginal) weights.
    aa = prices[a[:, 0]] - prices[b[:, 0]]
    alpha = (aa[:, u] + aa[:, v]) / 2
    bb = prices[:, u[:, 0]] - prices[:, v[:, 0]]
    beta = (bb[a] + bb[b]) / 2
    w = rho[a, b] * np.tile(F, 2)[:, None]
    source = 2 * np.einsum("asb,as->ab", np.exp(1j * T * beta), w)
    s = T - np.arange(T + 1)
    probe = np.einsum("tabp,bp->tab", np.exp(1j * s[:, None, None, None] * alpha), z)
    t = np.arange(8) % 4
    xy = []
    for g in [D, Y]:
        x = g[:, t[:, None], (e + np.arange(8) // 4)[:, None] % 6, tag, (j + site) % 6]
        if not single:
            x = (
                x
                + g[
                    :,
                    t[:, None],
                    (e + np.arange(8) // 4)[:, None] % 6,
                    tag,
                    (j + 1) % 6,
                ]
            )
        xy.append(x * Q[t, None] * Q[tag])
    x, y = xy
    kernel = np.sin(y) * (np.sinh(x) * probe.real - 1j * np.cosh(x) * probe.imag)
    return idle, np.einsum("t,tab,ab->b", window(s * C / (2 * BASE)), kernel, source)


def centre(j, weights, one, two):
    """A single two-component stop for the collective position."""
    z, dz = one
    d = (
        np.repeat(np.diff(RIM[[(j - 1) % 6, j, (j + 1) % 6]], axis=0), 4, axis=0)
        * np.tile(weights, 2)[:, None]
    )
    k = np.zeros(2)
    for _ in range(4):
        phase = np.exp(1j * d @ k)
        speed = (z * phase).imag @ d
        H = d.T @ ((z * phase).real[:, None] * d)
        assert np.linalg.eigvalsh(H).min() > 0
        if np.linalg.norm(speed) < 1e-15:
            break
        k -= np.linalg.solve(H, speed)
    assert np.linalg.norm(speed) < 1e-15
    dk = -np.linalg.solve(H, (dz * phase).imag @ d)
    z, dz = two
    path = weights[:, None] * (RIM[(j + 1) % 6] - RIM[j - 1])
    response = ((dz + 1j * z * (path @ dk)) * np.exp(1j * path @ k)).real
    return response[:, None] * RIM[j] / 2, np.linalg.norm(k)


def read(pos, E, F, D, Y):
    weights = weigh(density(-1), F)[1]
    weights /= weights.sum()
    distance = pos + SITES[None, :, :] - SITES[:, None, :]
    P = np.array([[ring_pair(E, r) for r in row] for row in distance])
    a = np.arange(4)
    result = []
    switched = []
    for e, j in product(range(6), repeat=2):
        i = (WORDS + e - 1) % 6
        h = (WORDS + j - 1) % 6
        prices = sum(
            Q[m] * Q[n] * P[m, n, i[:, m, None], h[:, n]]
            for m, n in product(a, repeat=2)
        )
        rho = density(-1)
        args = (e, j, prices, rho, F, D, Y)
        one = links(*args, ONE)
        two = links(*args, TWO)
        result.append(centre(j, weights, one, two))
        other = (e, j, prices, density(1), F, D, Y)
        control = links(*other, ONE)
        np.testing.assert_array_equal(one, control)
        switched.append(centre(j, weights, control, links(*other, TWO))[0])
    tags = np.mean([x for x, _ in result], axis=0)
    v = weights @ tags
    r = pos @ B
    return dict(
        position=pos.tolist(),
        inward=-v @ r / np.linalg.norm(r),
        switched=-weights @ np.mean(switched, axis=0) @ r / np.linalg.norm(r),
        member_inward=(-tags @ r / np.linalg.norm(r)).tolist(),
        transverse=v @ [-r[1], r[0]] / np.linalg.norm(r),
        max_stop=max(x for _, x in result),
    )


def measure():
    E, _, _, G = grids(1024)
    pos = np.array([[32, 0], [48, 0], [64, 0], [32, 32]])
    distance = pos[:, None, None, :] + SITES[None, None, :, :] - SITES[None, :, None, :]
    delta, index = np.unique(distance.reshape(-1, 2), axis=0, return_inverse=True)
    f, _, (D, Y) = propagate(G, delta, T, single=True)
    F = f ** (Q**2 / 16)
    rho = density(-1)
    odds, m = weigh(rho, F)
    A = (Q**2 * 6 / m).sum()
    b = -rho[TWO[0], TWO[1]].ravel()
    probe = (m @ (b * Q**2 * F**3)) / m.sum()
    pred = np.pi * K**2 / (128 * C) * A * probe
    data = []
    for x, ids in zip(pos, index.reshape(len(pos), 4, 4), strict=True):
        row = read(x, E, F, *(a[:, ids].transpose(0, 1, 3, 2, 4) for a in (D, Y)))
        row["ratio"] = row["inward"] * np.linalg.norm(x @ B) ** 2 / pred
        data.append(row)
    return dict(
        wait=T,
        odds=odds.tolist(),
        mass=m.sum(),
        active=A,
        passive=probe,
        coefficient=pred,
        records=data,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    path = HERE / "readings.json"
    data = measure()
    if parser.parse_args().verify:
        verify(data, json.loads(path.read_text()))
    else:
        path.write_text(json.dumps(data, indent=2) + "\n")
