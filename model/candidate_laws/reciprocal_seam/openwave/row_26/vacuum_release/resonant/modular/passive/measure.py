"""A terminal colour return after one unannounced random rim exchange."""

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..measure import (
    CHARGES,
    EDGES,
    IDENTITY,
    KAPPA,
    PORTS,
    RING,
    WORDS,
    Detector,
    Modes,
    Survey,
    meters,
    preparations,
    receipt,
    require,
    rim,
    swap_term,
)

HERE = Path(__file__).resolve().parent
HINGES = (262, 518, 774, 1030, 1033)
CENTRES = (261, 517, 773, 1029, 1034)
TURNS = np.array([4, 8, 12])
SCALE = 10**14


def receiver(det, index):
    """Check both arm histories at the terminal time, including the split writes."""
    f, a, c = PORTS[index], HINGES[index], CENTRES[index]
    ring = [int(u) for u, _ in rim(det.s, f)]
    i = ring.index(a)
    loop = ring[i:] + ring[:i] + [a]
    (b,) = set(map(int, det.s.g[a])) - set(ring)
    neighbours = sorted(map(int, det.s.g[c]))
    star = neighbours + [c]
    require(b in neighbours and not set(star) & set(ring), "Receiver stock")
    distance = nx.multi_source_dijkstra_path_length(nx.Graph(det.s.full.seams), RING)
    require(min(distance[u] for u in star) >= 5, "Nearby receiver")
    target = det.ch.C[:, det.faces[f]].toarray().ravel()
    for n in TURNS:
        for sign in (-1, 1):
            for send in (False, True):
                stock = dict(zip(star, [1, 2, 3, 5]))
                initial = stock.copy()
                writes = np.zeros(det.ch.S)

                def exchange(u, v):
                    step = swap_term(stock.get(u, 0), stock.get(v, 0))
                    stock[u], stock[v] = step.left, step.right
                    writes[det.idx[tuple(sorted((u, v)))]] += np.sign(v - u) * step.flux

                if send:
                    exchange(b, a)
                path = loop[::sign]
                for _ in range(n):
                    for u, v in zip(path, path[1:]):
                        exchange(u, v)
                if send:
                    exchange(b, a)
                require({k: v for k, v in stock.items() if v} == initial, "Lost stock")
                np.testing.assert_array_equal(writes, -sign * int(send) * n * target)
    return dict(face=f, hinge=a, reader=b, lower=c, colours=neighbours)


def exchanges(edge):
    """The colour-symmetric words are identified by their vacancy and lower."""

    def tags(w):
        return tuple({0: 0, 5: 5}.get(w.get(a, 0), 1) for a in RING)

    u, v = sorted(edge)
    for i, w in enumerate(WORDS):
        t = swap_term(w.get(u, 0), w.get(v, 0))
        final = dict(w)
        final[u], final[v] = t.left, t.right
        yield i, tags(w), tags(final), t.flux


def return_operator(edge, gram, n):
    """Sum the four paths ending in a colour return for each input word.

    gram is the complex Gram matrix of the freely evolved unit write and
    a terminal one-turn loop. The two coordinates below are their multipliers.
    """
    labels, amplitudes, endpoints = [], [], []
    for i, still, moved, write in exchanges(edge):
        for out, k, weight in ((still, 0, 1), (moved, write, 1j)):
            for turn in (0, n):
                # D(loop) acts last, after free radiation from the rim.
                phase = np.exp(1j * turn * k * gram[0, 1].imag)
                amplitudes.append(weight * phase / (2 * np.sqrt(2)))
                labels.append(i)
                endpoints.append((out, (k, turn)))
    final, coordinates = zip(*endpoints)
    coordinates = np.asarray(coordinates)
    product = coordinates @ gram @ coordinates.T
    norms = np.diag(product).real
    overlap = np.exp(product - (norms[:, None] + norms) / 2)
    common = np.all(np.asarray(final)[:, None] == np.asarray(final), axis=2)
    weights = np.array(amplitudes)[:, None] * IDENTITY[labels]
    return weights.conj().T @ (common * overlap) @ weights


def apparatus(det, modes, kicks, disp):
    ports = [det.faces[f] for f in PORTS]
    np.testing.assert_equal(det.ch.area("corners")[ports], np.ones(5))
    wires = det.ch.C[:, ports].toarray()
    loop = ((det.ch.C.T @ wires).T @ modes.faces) / modes.factor
    # Independent calibration via the real-space c2 pilot and c5 covariance.
    E = kicks.copy()
    B = np.zeros((det.ch.F, 5))
    for _ in range(2):
        det.step.step(E, B)
    g = B[ports]
    np.testing.assert_array_equal(g, np.diag(np.diag(g)))
    a = -g.diagonal() / (2 * KAPPA)
    b = np.sum(
        disp * modes.faces[ports] * modes.lam * np.cos(2 * modes.theta) / modes.factor,
        axis=1,
    )
    var = np.sum(loop**2, axis=1)
    nq = np.outer(TURNS, CHARGES)
    factors = np.exp(-np.outer(var, TURNS**2) / 2)
    response = (
        factors[:, :, None]
        * np.sin(a[:, None, None] * nq)
        * np.sinh(b[:, None, None] * nq)
        / 10
    )
    norms = np.linalg.norm(np.linalg.inv(response[:, :2]), ord=np.inf, axis=(1, 2))
    ops = np.zeros((2, 5, 3, 10, 10), complex)
    for t in (1, 2):
        evolved = disp * np.exp(-1j * t * modes.theta)
        for f, v in enumerate(loop):
            for e, d in enumerate(evolved):
                arms = np.stack([d, v])
                gram = arms.conj() @ arms.T
                if t == 2:
                    np.testing.assert_allclose(
                        gram[0, 1].imag, -g[f, e] / (2 * KAPPA), atol=1e-14
                    )
                for j, n in enumerate(TURNS):
                    ops[t - 1, f, j] += return_operator(EDGES[e], gram, n) / 5
    for o in ops:
        np.testing.assert_allclose(o, o.conj().swapaxes(-2, -1), atol=1e-14)
        spectrum = np.linalg.eigvalsh(o)
        require(spectrum.min() >= 0 and spectrum.max() <= 1, "Not a probability")
    off = ops.copy()
    i = np.arange(10)
    off[..., i, i] = 0
    require(abs(off[0]).max() < 1e-14, "Early interference")
    return (
        ops[1],
        response,
        dict(
            pilot=g.diagonal().round(15).tolist(),
            covariance=b.round(15).tolist(),
            variance=var.round(15).tolist(),
            inverse_bound=int(np.ceil(norms.max())),
        ),
    )


def cases(X):
    yield from preparations(X.sum(0))
    for e, pair in enumerate(X):
        for q, op in zip(CHARGES, pair):
            i, j = np.argwhere(np.triu(op, 1) > 0)[0]
            v = IDENTITY[i] + IDENTITY[j]
            yield f"port{e}_q{q}", np.outer(v, v) / 2


def experiment():
    s = Survey(4)
    run = receipt(s)
    det = Detector(s)
    modes = Modes(det)
    ports = [receiver(det, i) for i in range(5)]
    joint, X, kicks, disp = meters(s, det, modes)
    ops, M, cal = apparatus(det, modes, kicks, disp)
    off = ops * (1 - IDENTITY)
    np.testing.assert_allclose(
        off, np.einsum("enq,eqij->enij", M, X), rtol=0, atol=2e-15
    )
    rows = {}
    for name, rho in cases(X):

        def bins(prep):
            p = np.einsum("efij,ji->ef", ops, prep).real
            return np.rint(p * SCALE).astype(np.int64)

        signal = bins(rho)
        blank = bins(np.diag(np.diag(rho)))
        delta = (signal - blank) / SCALE
        found = np.linalg.solve(M[:, :2], delta[:, :2, None])[..., 0]
        energy = 52 - found.sum() / 2
        local = 50 + np.einsum("eij,ji->", joint[:, 3:].sum(1), rho).real
        require(abs(local - energy) < 1e-4, "Local energy mismatch")
        hold = (M[:, 2] * found).sum(1)
        require(np.max(abs(hold - delta[:, 2])) < 1.6e-14, "Third tour")
        rows[name] = dict(
            signal=signal.tolist(),
            dephased=blank.tolist(),
            energy=round(float(energy), 8),
            local=round(float(local), 10),
        )
    return dict(
        run={k: v for k, v in run.items() if k != "packet_overlap"},
        receivers=ports,
        turns=TURNS.tolist(),
        scale=SCALE,
        calibration=cal,
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = experiment()
    if args.verify:
        saved = json.loads((HERE / "readings.json").read_text())
        for field in ("receivers", "run", "turns", "scale"):
            require(saved[field] == data[field], "Changed apparatus")
        for field in ("pilot", "variance", "covariance"):
            np.testing.assert_allclose(
                saved["calibration"][field],
                data["calibration"][field],
                atol=1e-13,
                rtol=0,
            )
        require(data["calibration"]["inverse_bound"] <= 2301000000, "Gain")
        require(saved["rows"].keys() == data["rows"].keys(), "Changed preparations")
        for key, row in saved["rows"].items():
            new = data["rows"][key]
            for field in ("signal", "dephased"):
                np.testing.assert_allclose(row[field], new[field], rtol=0, atol=1)
            require(abs(row["energy"] - new["energy"]) < 1e-4, "Replay")
            require(abs(row["local"] - new["local"]) < 1e-9, "Parity")
        print("Verified remote returns, local parities and held tours.")
    else:
        print(json.dumps(data, indent=2))
