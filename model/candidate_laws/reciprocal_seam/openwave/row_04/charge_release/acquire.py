"""A collective charge source. Store a single receiving pair's electric moments."""

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import eigvalsh, polar

from ..quantum_flight.launch import complete
from ...row_23.pair_response import measure as native

HERE = Path(__file__).resolve().parent
RECORD = HERE / "electric.json"
S = 10**11
SEED = 2026121204
K = 1353
WAITS = (0, 1, 7, 13, 150, 151, 1024, 262144)
Q = np.array([[1.0, 1], [-1, 1], [0, -2]]) / np.sqrt([2, 6])


def require(x, why):
    if not x:
        raise ValueError(why)


def quant(x):
    return np.rint(np.asarray(x) * S).astype(np.int64).tolist()


def complex_counts(x):
    return quant(np.stack((x.real, x.imag), axis=-1))


def source(manifest):
    f, pairs, meta = native.preparation(native.LDC.resolve(), manifest)
    F, _ = complete()
    m = native.Instrument(f, pairs)
    np.testing.assert_array_equal(F.edges, f.chart.seams)
    np.testing.assert_allclose(f.phi, -np.angle(F.phase), atol=1e-13, rtol=0)
    ids = [p["seam"] for p in pairs]
    require(
        [tuple(F.edges[j]) for j in ids] == [(1, 3), (10, 11), (25, 66)], "contacts"
    )
    graph = nx.Graph(F.edges)
    owners = {v for j in ids for v in F.edges[j]}
    distance = nx.multi_source_dijkstra_path_length(graph, list(owners), weight=None)
    far = np.array([min(distance[u], distance[v]) for u, v in F.edges])
    candidates = np.flatnonzero(far == max(far))
    require(list(candidates) == [82] and far[82] == 7, "unique outer seam")
    B = np.zeros((80, len(F.edges)))
    for k, (u, v) in enumerate(F.edges):
        B[u, k] = 1
        B[v, k] = -1
    pool = sorted(set(graph) - owners)
    Y = np.zeros(80)
    Y[[1, 10, 25]] = -3

    def background(i):
        q = Y.copy()
        q[pool[i : i + 9]] = 1
        v = np.linalg.solve((B @ B.T)[1:, 1:], q[1:])
        e = B[1:].T @ v
        np.testing.assert_allclose(B @ e, q, atol=1e-12)
        np.testing.assert_allclose(F.c.T @ e, 0, atol=1e-12)
        return e

    e = background(0)
    d = (F.phase[:, None] - 1) * (F.write @ m.kicks)
    # Separate reconstruction from signed seam and face records.
    flux = -F.c.T @ m.kicks / 3
    E = F.c @ (flux / F.area[:, None]) / 3
    np.testing.assert_allclose(2 * F.field @ d.real, E, atol=1e-12)
    np.testing.assert_allclose(B @ E, 0, atol=1e-12)
    np.testing.assert_allclose(
        np.linalg.norm(d, axis=0) ** 2,
        [np.linalg.norm(m.free(tuple(a), 1)[1]) ** 2 for a in np.eye(3)],
        atol=1e-12,
    )
    angle = (9 + 6 * e[ids]) / 108
    # Compare both quadratures with the original zero-change convention.
    loss = np.linalg.norm(d, axis=0) ** 2 / 2
    z = np.exp(-loss + 1j * angle)
    x = np.exp(-1.5 * loss[0]) * np.cos(1.5 * (1 / 12 + background(6)[ids[0]] / 18))
    require(x > 0.99142, "one-count ambiguity")
    meta.update(
        dict(
            extra=pool[:9],
            shifts=quant(e[ids]),
            listener=list(map(int, F.edges[82])),
            distance=7,
            stationary=quant(e[82]),
            angle=quant(angle),
            ordinary=complex_counts(z),
            scale_control=dict(
                extra=pool[6:15],
                scale="3/2",
                shift=quant(background(6)[ids[0]]),
                contrast=quant(x),
            ),
        )
    )
    return F, d, angle, meta


def gram(d):
    h = d.conj().T @ d
    return np.exp(h - 0.5 * (np.diag(h)[:, None] + np.diag(h)[None, :]))


def prepare(d, L, marked=False):
    M = gram(d)
    if marked:
        M = np.eye(3)
    R = L.conj().T @ M @ L
    norm = float(np.trace(R).real)
    require(norm > 1e-10, "nonzero herald")
    return M, R, norm


def plane(d, L, marked=False):
    M, R, norm = prepare(d, L, marked)
    p1 = M * (d.conj().T @ d) * np.exp(-d.conj().T @ d)
    # All products including the zero-quantum sector and unresolved higher sectors.
    p0 = M * np.exp(-d.conj().T @ d)
    one = L.conj().T @ p1 @ L
    values = eigvalsh(one, R)
    return dict(
        blank=quant(norm / (8 * L.shape[1])),
        vacuum=quant(np.trace(L.conj().T @ p0 @ L).real / norm),
        one=quant(np.trace(one).real / norm),
        range_one=quant(values),
        range_blank=quant(eigvalsh(R) / 8),
    )


def packets(F, d):
    target = polar(d @ Q)[0]
    one = d @ (np.exp(-np.sum(abs(d) ** 2, axis=0) / 2)[:, None] * Q)
    norm = prepare(d, Q)[2]
    table = []
    for n in WAITS:
        t = F.phase[:, None] ** n
        current = t * one

        def match(u):
            return quant(abs(np.vdot(u, current)) ** 2 / (2 * norm))

        table.append([n, match(t * target), match(target), match(t.conj() * target)])
    return table


def stokes(m):
    # I, X, Y and Z are unnormalized signed electric moments of the retained reference.
    return np.stack(
        [
            m[:, 0, 0].real + m[:, 1, 1].real,
            2 * m[:, 0, 1].real,
            -2 * m[:, 0, 1].imag,
            m[:, 0, 0].real - m[:, 1, 1].real,
        ],
        axis=1,
    )


def detector(F, d, L, times, marked=False):
    M, R, norm = prepare(d, L, marked)
    c = F.field[82] / np.linalg.norm(F.field[82])
    # Direct coherent-history kernel <j|X(t)^2|i> on just the selected seam.
    u = (F.phase[None, :] ** times[:, None]) @ (c[:, None] * d)
    kernel = (1 + (u[:, :, None] + u[:, None, :].conj()) ** 2) * M.T[None, :, :]
    moments = np.einsum("ir,tij,js->trs", L, kernel, L.conj()) / norm
    np.testing.assert_allclose(moments, moments.conj().transpose(0, 2, 1), atol=1e-11)
    require(np.linalg.eigvalsh(moments).min() > 0, "all reference readings")
    return dict(
        reference=quant(stokes(R.T[None, :, :] / norm)[0]),
        moments=quant(stokes(moments)),
    )


def run(manifest):
    F, d, angle, info = source(manifest)
    # The common first phase is immaterial. The measured static differences can be removed.
    raw = np.exp(-1j * angle[:, None]) * Q
    times = np.random.default_rng(SEED).choice(262144, K, replace=False) + 1
    c = F.field[82] / np.linalg.norm(F.field[82])
    # Predict from the source and aperture before using any square readings.
    weight = polar((d @ Q).T * c)[0] * (1 - 1e-7)
    prep = dict(
        compensated=plane(d, Q),
        uncompensated=plane(d, raw),
        marked=plane(d, Q, True),
        uniform=plane(d, np.ones((3, 1)) / np.sqrt(3)),
    )
    # No inverse: summing out orthogonal stock labels kills all phase coherence.
    fields = dict(
        compensated=detector(F, d, Q, times),
        marked=detector(F, d, Q, times, True),
        raw=detector(F, d, raw, times),
    )
    require(
        np.linalg.norm(Q.sum(axis=0)) < 1e-15,
        "no positive interval gives zero successes",
    )
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        inputs={
            k: info[k]
            for k in [
                "seed",
                "archive_sha256",
                "ldc_sha256",
                "pairs",
                "extra",
                "shifts",
                "listener",
                "distance",
                "stationary",
                "angle",
                "ordinary",
                "scale_control",
            ]
        },
        design={f: native.sha(HERE / f) for f in ("DESIGN.md", "RECEIVER.md")},
        level=1,
        unit=S,
        source_filter="3/8",
        preparations=prep,
        packets=packets(F, d),
        field_unit=quant(np.linalg.norm(F.field[82])),
        phase_unit=10**14,
        phase=np.rint(-np.angle(F.phase) * 10**14).astype(np.int64).tolist(),
        prediction=complex_counts(weight),
        seed=SEED,
        waits=times.tolist(),
        measurements=fields,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(None if args.offline else native.MANIFEST)
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if args.write:
        with RECORD.open("x") as h:
            h.write(raw)
    else:
        require(raw == RECORD.read_text(), "receipt mismatch")
    print(data["preparations"])
    print(data["packets"])
