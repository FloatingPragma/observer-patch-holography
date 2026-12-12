"""Four named owners, their six exterior witnesses and a Gauss-balanced reference."""

from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from .....electric import CHARGE_THIRDS as CHARGE, repair_terms, swap_term
from ....row_30.cap_reading import measure as run
from ...agreed_records.replay import load
from ..measure import require

HERE = Path(__file__).resolve().parent
LDC = run.LAW.parents[3] / "large-defect-collider"
JOURNALS = {
    1: "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
    2: "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb",
}


def release(level, center, archive=None):
    saved = run.LAW / "runs" / f"level{level}-seed2026120113.npz"
    require(sha256(saved.read_bytes()).hexdigest() == JOURNALS[level], "Wrong journal")
    with np.load(saved, allow_pickle=False) as data:
        rows = data["primary_rows"]
        wiring = dict(
            level=level,
            seed="2026120113",
            owners=len(rows),
            peers=data["neighbors"],
            back=data["reverse"],
            enrolled=(rows[:, 4:7] >> 4) != 3,
        )
    if archive is not None:
        mounted, _ = run.read_run(archive, level)
        for key in ("peers", "back", "enrolled"):
            np.testing.assert_array_equal(mounted[key], wiring[key])
    peers = list(map(int, wiring["peers"][center]))
    priority = sorted(
        peers, key=lambda i: int.from_bytes(rows[i, 14:22], "little"), reverse=True
    )
    return wiring, priority


def enroll(wiring, center, missing):
    peers = wiring["peers"][center]
    mask = wiring["enrolled"].copy()
    mask[center] = peers != missing
    mask[peers, wiring["back"][center]] = mask[center]
    require(sum(mask[center]) == 2, "Bad mask")
    return wiring | dict(enrolled=mask)


def neighbourhood(wiring, center, peers):
    out = {
        a: sorted(
            int(b) for b in wiring["peers"][a][wiring["enrolled"][a]] if b != center
        )
        for a in peers
    }
    require(
        len({b for v in out.values() for b in v}) == sum(map(len, out.values())) == 6,
        "Missing private port",
    )
    return out


def ordering(wiring, center, first):
    peers = list(map(int, wiring["peers"][center]))
    return peers[first:] + peers[:first]


def openings(k, alphabet=range(7), *, first_only=True):
    """Use the registered strict test. The first candidate has a known vacancy."""
    first, spare = [s for s in range(3) if s != k]
    for b, c in product(alphabet, repeat=2):
        word = (0, b, c)
        fired = [bool(repair_terms(6, word[j])[0].collar) for j in (first, spare)]
        if fired[0] or (not first_only and fired[1]):
            yield word


def regional_input(center, peers, outer, k, word):
    """Orient the two internal and six outgoing contacts away from the center."""
    sites = {center: 6, **dict(zip(peers, word, strict=True))}
    bonds = {(center, a): Q(-3, 2) for i, a in enumerate(peers) if i != k}
    for a in peers:
        for b in outer[a]:
            sites[b] = 4
            bonds[a, b] = (CHARGE[sites[a]] + bonds.get((center, a), Q(0))) / 2
    return sites, bonds


def rest_tree(chart, center, peers):
    """Close the initial Gauss field outside the four-owner region."""
    active = set(map(int, np.flatnonzero(chart.member))) - {center, *peers}
    paths = {0: None}
    todo = deque([0])
    while todo:
        u = todo.popleft()
        for v in sorted(map(int, chart.peers[u][chart.enrolled[u]])):
            if v in active and v not in paths:
                paths[v] = u
                todo.append(v)
    require(paths.keys() == active, "External return tree disconnected")
    return paths


def balance(center, peers, paths, sites, bonds):
    """Hold the six witnesses at 4. Only distant compensators and exterior links change."""
    charges = {a: CHARGE[s] for a, s in sites.items()}
    remaining = -sum(charges.values())
    donors = sorted(paths.keys() - sites.keys())[:remaining]
    require(1 <= remaining == len(donors) <= 9, "Compensator capacity")
    charges.update(dict.fromkeys(donors, 1))
    deficit = dict.fromkeys([center, *peers, *paths], Q(0))
    deficit.update(charges)
    field = dict(bonds)
    for (a, b), f in bonds.items():
        deficit[a] -= f
        deficit[b] += f
    for a in reversed(paths):
        b = paths[a]
        if b is not None:
            field[a, b] = deficit[a]
            deficit[b] += deficit[a]
            deficit[a] = 0
    require(not any(deficit.values()), "Unbalanced flux")
    return field, charges


def star_energy(sites, bonds):
    """Read the sharp charge increments and coherent exchange parity before logging a birth coin."""
    keys = list(sites)
    index = {a: i for i, a in enumerate(keys)}
    edges = list(bonds)
    wave = {}
    for t in repair_terms(*(sites[a] for a in edges[0]), bonds[edges[0]]):
        require(t.collar is not None, "Missing strict service")
        stocks = sites | dict(zip(edges[0], (t.left, t.right), strict=True))
        currents = bonds | {edges[0]: t.flux}
        for a, b in edges[1:]:
            (quiet,) = repair_terms(stocks[a], stocks[b], currents[a, b])
            require(
                quiet.collar is None
                and (quiet.left, quiet.right, quiet.flux)
                == (stocks[a], stocks[b], currents[a, b]),
                "Another primary changed a stock",
            )
        wave[tuple(stocks.values()), tuple(currents.values()), t.collar] = Q(
            t.amplitude
        )
    require(
        len(wave) == 4 and sum(c * c for c in wave.values()) == 1, "Bad birth column"
    )
    readings = []
    for j, (a, b) in enumerate(edges):
        load_work = power = parity = Q(0)
        for (labels, pointers, coin), amplitude in wave.items():
            left, right = index[a], index[b]
            x, y = labels[left], labels[right]
            load_work += amplitude**2 * 8 * (load(x) - load(y)) ** 2
            power += amplitude**2 * pointers[j] ** 2
            t = swap_term(x, y, pointers[j])
            new = list(labels)
            new[left], new[right] = t.left, t.right
            links = list(pointers)
            links[j] = t.flux
            parity += amplitude * wave.get((tuple(new), tuple(links), coin), 0)
        readings.append((load_work, (1 - parity) / 2, power))
    require(readings[0] == (0, 1, Q(9, 4)), "Lost singlet or non-centered birth flux")
    return readings


def pilot(label):
    """Calibrate a spare two-contact port against two neutral upper singles."""
    flux = Q(CHARGE[label], 2)
    swap = swap_term(label, 4, flux)
    odd = Q(int((label, 4, flux) != (swap.left, swap.right, swap.flux)), 2)
    return (16 * (load(label) - 1) ** 2, 2 * odd, 2 * flux**2)


def gap(alphabet):
    return tuple(
        Q(ground) - Q(sum(v), len(alphabet))
        for ground, v in zip(pilot(0), zip(*(pilot(k) for k in alphabet)), strict=True)
    )


def panel(center, peers, outer, k, alphabet=range(7)):
    rows = []
    for word in openings(k, alphabet):
        sites, fields = regional_input(center, peers, outer, k, word)
        data = star_energy(sites, fields)
        rows.append(tuple(sum(v) for v in zip(*data)))
    return tuple(Q(sum(v), len(rows)) for v in zip(*rows))
