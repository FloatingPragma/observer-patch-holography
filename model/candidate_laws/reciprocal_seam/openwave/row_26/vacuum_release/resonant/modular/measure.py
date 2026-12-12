"""Joint parity records, local phase recoil and two independent light readings."""

import argparse
import json
from math import log
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
from scipy.special import entr

from ......electric import swap_term
from .....receipts import matches
from .....row_27.phase_source.measure import (
    Detector,
    KAPPA,
    Modes,
    Survey,
    receipt,
    require,
    rim,
)
from .....row_27.phase_source.stationary.measure import probability
from ...band_drift.measure import clean
from ..shell import Q, RING, bound, certificate, sources

HERE = Path(__file__).resolve().parent
PORTS = (5, 155, 291, 427, 3)
IDENTITY = np.eye(10)
WORDS = list(sources())
EDGES = list(zip(RING, RING[1:] + RING[:1]))
CHARGES = np.array([1, 4])
N = 2**32
T = Q(1, 100)
SCALE = 10**13


def meters(s, det, modes):
    """Compress the actual signed swaps, while retaining all their outcomes."""
    joint = np.zeros((5, 5, 10, 10))
    transfers = np.zeros((5, 2, 10, 10))
    kicks = np.zeros((5, det.ch.S))
    for k, (a, b) in enumerate(EDGES):
        kicks[k, det.idx[tuple(sorted((a, b)))]] = 1
    disp = (det.ch.C.T @ kicks.T).T @ modes.faces / modes.factor
    for t in certificate(s)["moves"]:
        i, j = t["start"], t["end"]
        a, b = t["edge"]
        if a not in RING or b not in RING:
            continue
        e = EDGES.index((a, b) if (a, b) in EDGES else (b, a))
        outer = (RING[e - 1], RING[(e + 2) % 5])
        n = sum(WORDS[i].get(p, 0) in (1, 2, 3) for p in outer)
        # Letters in order E0 E1 E2 O1 O2. Purely quiet swaps have no O0.
        if i == j:
            require(n == 0 and t["write"] == 0, "Quiet")
            joint[e, 0, i, i] = 1
            continue
        require(n in (1, 2) and ((j is None) == (n == 1)), "Witness")
        joint[e, n, i, i] = joint[e, n + 2, i, i] = 0.5
        if j is not None:
            q = abs(t["write"])
            d = q * disp[e]
            f = np.exp(-(d @ d) / 2)
            transfers[e, {1: 0, 4: 1}[q], i, j] = f
            joint[e, 2, i, j] = f / 2
            joint[e, 4, i, j] = -f / 2
    np.testing.assert_allclose(joint.sum(1), np.broadcast_to(IDENTITY, (5, 10, 10)))
    np.testing.assert_allclose(np.trace(joint, axis1=-2, axis2=-1), 2)
    require(np.linalg.eigvalsh(joint).min() >= 0, "Negative letter")
    return joint, transfers, kicks.T, disp


def phase_masks():
    return np.array(
        [
            [np.diag([w.get(a, 0) == tag for w in WORDS]).astype(float) for a in RING]
            for tag in (0, 5)
        ]
    )


def current(B):
    """Occupation after opposite phase kicks, in the exposure clock."""
    m = phase_masks()
    R = IDENTITY + (1j - 1) * m
    left = R.conj().swapaxes(-2, -1)
    velocity = 1j * (B @ m - m @ B)
    slope = (left @ velocity @ R - R @ velocity @ left) / 2
    U = expm(-1j * float(T) * B)
    p = U.conj().T @ m @ U
    return slope, np.stack([left @ p @ R, R @ p @ left])


def tour(det, e, opposite=False):
    """A satellite face. The ordinary sender is a colour on both resonant pairs."""
    sender = RING[(e + 3) % 5] if opposite else RING[e - 1]
    walk = [a for a, _ in rim(det.s, PORTS[e])]
    require(not set(walk) & set(RING), "Rim contact at port")
    g = nx.Graph(det.s.full.seams)
    g.remove_nodes_from(set(RING) - {sender})
    path = nx.shortest_path(g, sender, min(walk))
    route = path + walk[:0:-1] + path[::-1]
    launch = det.ch.C[:, det.faces[PORTS[e]]].toarray().ravel()
    for w in WORDS:
        for length in (1, 2):
            stock = np.zeros(len(det.s.g), dtype=int)
            for a, b in w.items():
                stock[a] = b
            old = stock.copy()
            field = np.zeros(det.ch.S)
            for _ in range(length):
                for a, b in zip(route, route[1:]):
                    r = swap_term(int(stock[a]), int(stock[b]))
                    stock[a], stock[b] = r.left, r.right
                    field[det.idx[tuple(sorted((a, b)))]] += (
                        int(np.sign(b - a)) * r.flux
                    )
            require(np.array_equal(old, stock), "Sender retained")
            q = {0: 0, 5: -3}.get(w.get(sender, 0), 1)
            np.testing.assert_array_equal(field, q * length * launch)
    return route, launch


def optical(det, modes, kicks, disp):
    """Outgoing field after a single balanced exposure at the chosen edge."""
    routes, drive = zip(*(tour(det, e) for e in range(5)))
    launch = np.column_stack(drive)

    def run(E, steps=8):
        E = E.copy()
        B = np.zeros((det.ch.F, E.shape[1]))
        for _ in range(steps):
            det.step.step(E, B)
        return B[[det.faces[f] for f in PORTS], range(5)]

    pilot = run(kicks)
    g = np.rint(SCALE * pilot) / SCALE
    weights, observed = [], []
    # Two independently run contrasts. The first expression is the reader
    # calibration. The second follows the two coherent arms and radiated field.
    drive = ((det.ch.C.T @ launch).T @ modes.faces / modes.factor) * np.exp(
        -8j * modes.theta
    )
    for n in (1, 2):
        weights.append(
            g[:, None] * CHARGES / 2 * np.sin(n * g[:, None] * CHARGES / KAPPA)
        )
        columns = []
        for q in CHARGES:

            def out(sign):
                shifts = []
                for rot, d in zip(drive, disp):
                    z = np.stack((n * rot, -n * rot))
                    a, b = probability(z, q * d, sign)
                    shifts.append((a - b) / 2)
                return run(kicks * q * np.array(shifts))

            columns.append((out(1) - out(-1)) / 2)
        observed.append(np.column_stack(columns))
    A = np.stack(weights, axis=1)
    raw = np.stack(observed, axis=1)
    gap = np.exp(-np.sum(disp**2, axis=1)[:, None] * CHARGES**2 / 2)
    np.testing.assert_allclose(raw, A * gap[:, None, :], atol=2e-13, rtol=0)
    # Change the transmitter to the unique opposite owner of the selected edge.
    other = [tour(det, e, True)[0] for e in range(5)]
    for e in range(5):
        for i in range(10):
            if (i // 2 + (2 if i % 2 == 0 else 0)) % 5 == e:
                for w in (WORDS[i], WORDS[(i + 1) % 10]):
                    require(
                        w.get(RING[(e + 3) % 5], 0) == (5 if i % 2 else 0),
                        "Opposite label",
                    )
    alt = np.zeros((5, 2))
    alt[:, 0] = -g * np.sin(3 * g / KAPPA) / 2
    # Obtain the independent one-turn response also via the coherent arms.
    vals = []
    for rot, d in zip(drive, disp):
        z = np.stack((-3 * rot, 3 * rot))
        a, b = probability(z, d, 1) - probability(z, d, -1)
        vals.append((a - b) / 4)
    alt_raw = run(kicks * np.array(vals)) / gap[:, 0]
    np.testing.assert_allclose(alt_raw, alt[:, 0], rtol=0, atol=2e-13)
    inverse_alt = np.linalg.inv(np.stack([A[:, 0], alt], axis=1))
    inv = np.linalg.inv(A)
    # Error for independent readings rounded once at each amplitude.
    gain = np.max(np.abs(inv).sum(axis=2))
    return (
        raw / gap[:, None, :],
        inv,
        alt_raw,
        inverse_alt,
        dict(
            opposite_routes=routes_as_lists(other),
            opposite_gain=float(np.abs(inverse_alt).sum(2).max()),
            ports=list(PORTS),
            routes=routes_as_lists(routes),
            pilot_bins=np.rint(SCALE * pilot).astype(int).tolist(),
            loop=run(launch, 16).tolist(),
            reader=A[0].tolist(),
            determinant=float(np.linalg.det(A[0])),
            largest_row_sum=float(gain),
        ),
    )


def routes_as_lists(routes):
    return [list(map(int, r)) for r in routes]


def preparations(X):
    """Two stationary nulls, the two collective extremes and a localized control."""
    C = X.sum(0)
    yield "ordinary", IDENTITY / 10
    for s in (1, -1):
        v = np.ones(10)
        v[1::2] = s
        yield ("even" if s == 1 else "odd"), np.outer(v, v) / 10
    for name, scale in (("same_work", 1), ("same_weak_light", 16)):
        op = X[0] + scale * X[1]
        cube = C @ C @ C
        d = cube - C * (cube * op).sum() / (C * op).sum()
        require(np.linalg.norm(C @ d - d @ C) < 1e-11, "Drift")
        yield name, (IDENTITY + d / (2 * np.linalg.norm(d, 2))) / 10
    yield "one_word", np.outer(IDENTITY[0], IDENTITY[0])
    yield (
        "imaginary",
        (
            IDENTITY
            + 0.5j
            * (np.outer(IDENTITY[0], IDENTITY[1]) - np.outer(IDENTITY[1], IDENTITY[0]))
        )
        / 10,
    )


def returns(rho, count, A, ports, ports_disp):
    """Unsubtracted magnetic means. Columns are parked and exchanged at ± drive."""
    # An imaginary quadrature of either resonant pair can
    # change both tour readings equally. Use the forward i -> i+1 write.
    dark, carrier = [], []
    for e, (a, b) in enumerate(EDGES):
        u, v = sorted((a, b))
        q = np.array([{0: 0, 5: -3}.get(w.get(RING[e - 1], 0), 1) for w in WORDS])
        k = [swap_term(w.get(u, 0), w.get(v, 0)).flux for w in WORDS]
        dark.append(np.dot(k, rho.diagonal().real) / 2)
        carrier.append(np.dot(q, rho.diagonal().real))
    g = np.array(ports["pilot_bins"]) / SCALE
    base = np.array(ports["loop"]) * carrier
    added = np.outer(g * dark, [1.0, 1.0])
    for i in range(10):
        j = (i + 1) % 10
        e = ((i // 2) + (2 if i % 2 == 0 else 0)) % 5
        u, v = sorted(EDGES[e])
        d = swap_term(WORDS[i].get(u, 0), WORDS[i].get(v, 0)).flux
        # <R| i S |L> gives -Im(rho_LR) at zero pulse phase.
        f = np.exp(-np.sum(ports_disp[e] ** 2) * d * d / 2)
        added[e] -= (
            g[e] * d * rho[i, j].imag * f * np.cos(g[e] * d * np.arange(1, 3) / KAPPA)
        )
    odd = np.einsum("eij,ej->ei", A, count)
    parked = np.outer(base, [1.0, 2.0])
    raw = np.stack(
        [parked, parked + added + odd, -parked, -parked + added - odd], axis=-1
    )
    bins = np.rint(raw * SCALE).astype(np.int64)
    signed = (bins @ [-1, 1, 1, -1]) / (2 * SCALE)
    return bins, signed


def experiment():
    s = Survey(4)
    run = receipt(s)
    det = Detector(s)
    modes = Modes(det)
    joint, transfers, kicks, disp = meters(s, det, modes)
    X = transfers.sum(0)
    B = -X.sum(0) / 2
    slope, kicked = current(B)
    # Equality of the operators checks the full tangent space, including currents.
    np.testing.assert_allclose(slope.sum(1), X)
    odd = joint[:, 3:].sum(1)
    np.testing.assert_allclose(odd.sum(0), 2 * IDENTITY + B)
    A, inv, alt, inv_alt, ports = optical(det, modes, kicks, disp)
    rows = {}
    for name, rho in preparations(X):
        require(np.linalg.eigvalsh(rho).min() > -1e-12, "Preparation")

        def read(op):
            return np.einsum("...ij,ji->...", op, rho).real

        energy = float(read(B) + 52)
        bank = read(joint)
        o = bank[:, 3:].sum(1)
        np.testing.assert_allclose(energy, 50 + o.sum())
        recoil = read(kicked)
        measure = (recoil[0] - recoil[1]) / (2 * float(T))
        count = read(transfers)
        bins, field = returns(rho, count, A, ports, disp)
        x = np.einsum("eij,ej->ei", inv, field)
        np.testing.assert_allclose(x, count, atol=1e-6, rtol=0)
        alternate = np.rint(SCALE * alt * count[:, 0]).astype(int)
        extra = np.stack([field[:, 0], alternate / SCALE], axis=1)
        found = np.einsum("eij,ej->ei", inv_alt, extra)
        np.testing.assert_allclose(found, count, atol=1e-10, rtol=0)
        rows[name] = dict(
            opposite_signed_bins=alternate.tolist(),
            energy=energy,
            joint=bank.tolist(),
            sum_currents=count.sum(0).tolist(),
            entropy=float(entr(np.stack([o, 1 - o])).sum()),
            neighbours=float(entr(bank).sum() - entr(np.stack([o, 1 - o])).sum()),
            parity_slope=float((o - 0.4).sum() * log(1.5)),
            released=recoil.tolist(),
            from_release=float(52 - measure.sum() / 2),
            weak=float(count.sum(0) @ [1, 16]),
            return_bins=bins.tolist(),
            from_light=float(52 - x.sum() / 2),
        )
    return clean(
        dict(
            run={k: v for k, v in run.items() if k != "packet_overlap"},
            ports=ports,
            exposure=float(T),
            steps=N,
            clock_error=float(bound(N)(T)),
            scale=SCALE,
            rows=rows,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    results = experiment()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", results), "Changed rim records")
        print("Verified five joint registers, phase recoil and two returned signals.")
    else:
        print(json.dumps(results, indent=2))
