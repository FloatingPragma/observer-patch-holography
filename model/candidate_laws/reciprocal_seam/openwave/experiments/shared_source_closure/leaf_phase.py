"""Weigh natural charged leaves with the c4 step and follow a tagged stock."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations, islice, product
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ....engine import native_inputs
from ...row_26.guard_reconstruction import sphere_transfer as sphere

HERE = Path(__file__).resolve().parent
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])


def census(archive):
    levels = []
    for level in range(1, 5):
        name = f"level{level}"
        raw = (archive / name / "manifest.json").read_bytes()
        manifest = json.loads(raw)
        n = manifest["owners"]
        if manifest["release"] != "20261203-electric-seams-v1" or not (
            manifest["closure_certified"] and manifest["reporting_owners"] == n
        ):
            raise ValueError("Requires a complete settled electric release")

        def table(filename, dtype, width):
            path = f"{name}/material/{filename}"
            data = (archive / path).read_bytes()
            if sha256(data).hexdigest() != manifest["files"][path]["sha256"]:
                raise ValueError(path)
            return np.frombuffer(data, dtype).reshape(n, width)

        graph = table("neighbors.u32", "<u4", 3)
        rows = table("rows.u8", "u1", 48)
        electric = table("electric.i8", "i1", 8)
        _, loads = native_inputs(graph, table("reverse.u8", "u1", 3), rows)
        ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
        served = (ranks > 0) & (ranks < 65535)
        adjacent = [tuple(map(int, row[mask])) for row, mask in zip(graph, served)]
        born = rows[:, 2] == 2
        negative = born & (electric[:, 6] == -3)
        leaves = []
        for home in np.flatnonzero(born & (served.sum(axis=1) == 1)).tolist():
            (peer,) = adjacent[home]
            if graph[home, rows[home, 3]] != peer or rows[peer, 2] != 2:
                raise ValueError("Unmatched native strict birth")
            leaf_q, peer_q = map(int, electric[[home, peer], 6])
            if sorted((leaf_q, peer_q)) != [-3, 0] or loads[home] + loads[peer] != 2:
                raise ValueError("Wrong native two-ended charge or precursor")
            leaves.append(
                dict(leaf=home, peer=peer, initial=int(loads[home]), charge=leaf_q)
            )
        levels.append(
            dict(
                level=level,
                manifest=sha256(raw).hexdigest(),
                owners=n,
                negative_births=int(negative.sum()),
                strict_leaves=leaves,
            )
        )
    return levels, adjacent


def density(dwell, initial, gain=1):
    # Trace the actually written collar *after* the electric step. The two
    # coherent stock placements are compared by a gauge-dressed exchange.
    left = 6 if initial == 2 else 0
    sectors = {}
    for term in repair_terms(left, 6 - left, flux=CHARGE_THIRDS[left]):
        vector = sectors.setdefault(term.collar, np.zeros(2, dtype=complex))
        if term.flux != CHARGE_THIRDS[term.left]:
            raise ValueError("The leaf record violates the one-link Gauss law")
        index = int(term.left == 5)
        vector[index] += complex(term.amplitude) * np.exp(
            -1j * gain * dwell * term.flux**2 / 108
        )
    rho = sum(np.outer(v, v.conj()) for v in sectors.values())
    if not np.isclose(np.trace(rho), 1):
        raise ValueError("Incomplete collar trace")
    return rho


def read_quadratures(rho, n):
    # Construct each detector separately. The normalized X+iY expectation
    # selects the jointly charged versus jointly neutral placement.
    value = 0j
    for settings in product((X, Y), repeat=n):
        op = np.ones((1, 1))
        weight = 1
        for setting in settings:
            op = np.kron(op, setting)
            if setting is Y:
                weight *= 1j
        value += weight * np.trace(rho @ op).real
    return value


def checked_fringe(initials, dwell, gain=1):
    joint = np.ones((1, 1))
    for initial in initials:
        joint = np.kron(joint, density(dwell, initial, gain))
    return read_quadratures(joint, len(initials)) / (-1) ** len(initials)


def path(graph, start, end, blocked=()):
    queue, previous = deque([start]), {start: None}
    while queue:
        a = queue.popleft()
        if a == end:
            route = []
            while a is not None:
                route.append(a)
                a = previous[a]
            return route[::-1]
        for b in sorted(graph[a]):
            if b not in blocked and b not in previous:
                previous[b] = a
                queue.append(b)
    return []


def common_cut(graph, starts):
    # Fill the distal site first. The parked first tag must not take part
    # in transporting the second. Rank candidates only by routing distance.
    options = []
    for a, neighbors in enumerate(graph):
        if len(neighbors) != 1:
            continue
        (b,) = neighbors
        if len(graph[b]) != 2 or {a, b}.intersection(starts):
            continue
        c = next(i for i in graph[b] if i != a)
        first = path(graph, starts[0], a, (starts[1],))
        second = path(graph, starts[1], b, (a,))
        if first and second:
            options.append((len(first) + len(second), a, b, c, first, second))
    _, a, b, c, first, second = min(options)
    # Both tagged stocks were formed at the measured leaves. Other route
    # stocks in this commissioned comparison are neutral. Six remote +1
    # stocks compensate the initial two -3s and stay off the transport paths.
    candidates = sorted(set(range(len(graph))) - set(first + second))
    remote = list(islice((i for i in candidates if path(graph, c, i)), 6))
    if len(remote) != 6:
        raise ValueError("Missing compensators")
    stocks = {i: 1 for i in remote} | dict.fromkeys(starts, 5)
    bridge_flux, readings = 0, [0]
    for route in (first, second):
        for u, v in zip(route, route[1:]):
            left, right = stocks.get(u, 4), stocks.get(v, 4)
            if left != 5 or CHARGE_THIRDS[right]:
                raise ValueError("The tagged charge or neutral receiver changed")
            sign = 1 if (u, v) == (b, c) else -1 if (v, u) == (b, c) else 0
            prior = sign * bridge_flux
            term = swap_term(left, right, prior)
            if sign:
                bridge_flux += sign * (term.flux - prior)
            stocks[u], stocks[v] = term.left, term.right
            if bridge_flux != sum(CHARGE_THIRDS[stocks.get(i, 4)] for i in (a, b)):
                raise ValueError("Routed current disagrees with the enclosed stocks")
        readings.append(int(bridge_flux))
    return dict(
        enclosed=[a, b],
        oriented_seam=[b, c],
        routes=[first, second],
        compensators=remote,
        flux=readings,
        twice_electric_energy=[v * v for v in readings],
    )


def run(archive):
    levels, graph = census(archive)
    leaves = levels[-1]["strict_leaves"]
    charged = [row for row in leaves if row["charge"] == -3 and row["initial"] == 0]
    held = []
    for a, b in combinations(charged, 2):
        if len({a["leaf"], a["peer"], b["leaf"], b["peer"]}) != 4:
            raise ValueError("Overlapping copies")
        single = (
            np.angle(
                checked_fringe([a["initial"]], 5) / checked_fringe([a["initial"]], 2)
            )
            / 3
        )
        for dwell in (7, 11):
            observed = checked_fringe([a["initial"], b["initial"]], dwell)
            predicted = np.exp(2j * single * dwell)
            if abs(observed - predicted) > 1e-13:
                raise ValueError("Separated-copy phase failed the held prediction")
            held.append(
                dict(
                    leaves=[a["leaf"], b["leaf"]],
                    dwell=dwell,
                    measured_xy=[
                        round(float(v), 12) for v in (observed.real, observed.imag)
                    ],
                    one_copy_rate=round(float(single), 12),
                    predicted_phase=round(2 * float(single) * dwell, 12),
                )
            )
    stock = (5, 4, -3)
    returned = []
    for _ in range(3):
        returned.append(list(stock))
        term = swap_term(*stock)
        stock = (term.left, term.right, term.flux)
    return dict(
        release="20261203-electric-seams-v1",
        census=levels,
        joint_holdouts=held,
        tagged_leaf_peer_flux=returned,
        half_squared_flux_units=[4.5, 0, 4.5],
        same_cut=common_cut(graph, [row["leaf"] for row in charged[:2]]),
        bridge_gain_controls={
            str(k): round(float(np.angle(checked_fringe([0], 7, k))), 12)
            for k in (0, 1, 2)
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=sphere.DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        if result != (HERE / "leaf-phase.json").read_text():
            raise SystemExit("The charged-leaf comparison changed")
        print(
            "Verified the leaf census, two-copy quadratures, returned tag and common-cut control."
        )
    else:
        print(result, end="")
