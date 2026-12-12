"""Late circulation signals on the complete c2 chart. Run as a module."""

from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)

PRIME = 1000003


def charts(level, full=False):
    graph, reverse, enrolled = loop.charts.archive(level)
    if full:
        enrolled = np.ones_like(enrolled)
    chart = loop.charts.sphere_chart(
        "observer 0", "registered", graph, reverse, enrolled
    )
    assert 2 * sum(chart.areas) == len(graph)
    return chart


def filters(d):
    """Map a 2d-sample block to contractions with K^i at its middle pair."""
    a = sp.eye(2 * d)
    pairs = []
    for i in range(d):
        pairs.append(a[d - i - 1 : d - i + 1, :])
        a = 9 * (2 * a[1:-1, :] - a[:-2, :] - a[2:, :])
    return [sp.Matrix.vstack(*(pair[k, :] for pair in pairs)) for k in (0, 1)]


def calibrate(echo, d):
    """Rational matrix for the measured projected inverse energy, from a self-echo."""
    assert len(echo) == 2 * d + 1
    m = [sp.Rational(v) * 9**i for i, v in enumerate(loop.moments(echo))]
    moment = sp.Matrix(d + 1, d + 1, lambda i, j: m[i + j])
    gram = moment[:d, :d]
    # Gram of [x,Kx,...,K^d x]. Schur complement zero certifies exact closure.
    assert gram.det() != 0 and moment.det() == 0
    s_inv = moment[:d, 1:].inv()
    first, second = filters(d)
    delta = s_inv * (first - second)
    cross = first.T * s_inv * second
    return 9 * delta.T * gram * delta + (cross + cross.T) / 2


def quadratic(t, sample):
    v = sp.Matrix(sample)
    return (v.T * t * v)[0]


def symmetric():
    """Exact delayed decoder. Complete enrollment has many invisible modes."""
    c = charts(1, full=True)
    i, d = 1, 10
    assert c.areas[i] == 1 and any(0 in c.seams[e] for e in c.curl[i])
    delays = [27, 63, 119]
    # Reciprocity of p_n(K) computes all columns with one x_i launch.
    rows = loop.readbacks(
        c.curl, c.areas, {i: 1}, range(c.faces), max(delays) + 2 * d - 1
    )
    t = calibrate([row[i] for row in rows[: 2 * d + 1]], d)
    w = sum(c.areas)
    records = []
    for j in range(c.faces):
        if j == i:
            continue
        q = []
        for (a, b), start in zip([(0, 1), (1, 1), (1, -1)], delays, strict=True):
            block = [a * row[i] + b * row[j] for row in rows[start : start + 2 * d]]
            q.append(quadratic(t, block))
        remote, plus, minus = q
        fraction = (minus - plus) / 4
        assert fraction == c.areas[j] / w
        assert remote >= fraction**2 / (1 - 1 / w)
        records.append([j, str(fraction), str(remote)])
    # A collision at every appointment by symmetry. A difference can be invisible.
    collision = next(
        (j, k)
        for k in range(c.faces)
        for j in range(k)
        if all(row[j] == row[k] for row in rows)
    )
    assert c.curl[collision[0]] != c.curl[collision[1]]
    t_bound = sum(map(abs, t))
    weakest = min(c.areas) ** 2 / (w * (w - 1))
    return dict(
        level=1,
        enrollment="full control",
        rim=[list(c.seams[e]) for e in c.curl[i]],
        registered_area=str(w),
        faces=c.faces,
        visible=d,
        delays=delays,
        window=2 * d,
        calibration=2 * d + 1,
        identical_pair=list(collision),
        uniform_peak_squared_floor=str(weakest / t_bound),
        columns=[
            "remote face",
            "decoded weight fraction",
            "delayed projected response",
        ],
        records=records,
    )


def mod(q):
    q = Q(q)
    return q.numerator * pow(q.denominator, -1, PRIME) % PRIME


def inverse(a):
    """A nonzero determinant modulo PRIME certifies nonsingularity over Q."""
    n = len(a)
    b = np.column_stack((a, np.eye(n, dtype=np.int64)))
    det = 1
    for j in range(n):
        i = j + np.flatnonzero(b[j:, j])[0]
        if i != j:
            b[[i, j]] = b[[j, i]]
            det = -det
        det = det * int(b[j, j]) % PRIME
        row = b[j] * pow(int(b[j, j]), -1, PRIME) % PRIME
        b = (b - np.outer(b[:, j], row)) % PRIME
        b[j] = row
    assert det and np.array_equal(a @ b[:, n:] % PRIME, np.eye(n))
    return b[:, n:], det


def digest(a):
    return sha256(np.asarray(a, dtype="<i8").tobytes()).hexdigest()


def private(level):
    """Late single-seam recovery. Modular replay, no numerical eigenvectors."""
    c = charts(level)
    f, d = c.faces, c.faces - 1
    p = PRIME
    # Every reduced dot product of field residues is safe in signed int64.
    assert max(f, len(c.seams)) * p**2 < 2**63
    C = np.zeros((len(c.seams), f), dtype=np.int64)
    for j, col in enumerate(c.curl):
        for i, s in col.items():
            C[i, j] = s
    assert not (C @ np.ones(f, dtype=np.int64)).any()
    ports = [i for i, link in enumerate(c.seams) if 0 in link]
    edge = next(i for i in ports if C[i].any())
    bridges = [list(c.seams[i]) for i in ports if not C[i].any()]
    assert all(c.bridge(i) == (not C[i].any()) for i in ports)
    e = C[edge]
    G = C.T @ C
    inv_a = np.array([mod(1 / a) for a in c.areas], dtype=np.int64)
    # K C = C P. In face coordinates a receiver row advances by right P.
    pt = csr_matrix((inv_a[:, None] * G % p).T)
    transfer = 2 * csr_matrix(np.eye(f, dtype=np.int64)) - pt * mod(Q(1, 9))
    transfer.data %= p
    # Local kick at the same seam. K e_edge = C A^-1 e^T.
    # Iterate the registered kick response as differences E_{n+1}-E_n.
    prev = np.zeros(f, dtype=np.int64)
    cur = -mod(Q(1, 9)) * (inv_a * e % p) % p
    echo = [1]
    for _ in range(2 * d + 1):
        echo.append((echo[-1] + int(e @ cur)) % p)
        prev, cur = cur, (transfer.T @ cur - prev) % p
    # Convert the observed scalar echo to K moments by centred differences.
    # Even reflection about -1/2 holds exactly for this calibration launch.
    data = np.array(echo, dtype=np.int64)
    moments = [1]
    for k in range(1, 2 * d + 2):
        # Recover K^k at t=0 from the known time-reflected previous sample.
        data = 9 * (2 * data[:-1] - np.r_[data[:1], data[:-2]] - data[1:]) % p
        moments.append(int(data[0]))
    ix = np.add.outer(np.arange(d), np.arange(d)) + 2
    H = np.asarray(moments)[ix]
    S = np.asarray(moments)[ix + 1]
    hinv, det_h = inverse(H)
    sinv, det_s = inverse(S)

    # Each column is the scalar record for a different unit face intervention.
    delay = 1003
    previous, current = e.copy(), e.copy()
    blocks = []
    for n in range(delay + 2 * d + 2):
        if n >= delay:
            blocks.append(current)
        previous, current = current, (transfer @ current - previous) % p
    raw = np.array(blocks)
    data = raw
    pairs = []
    for k in range(1, d + 1):
        data = 9 * (2 * data[1:-1] - data[2:] - data[:-2]) % p
        pairs.append(data[d - k : d - k + 2])
    x, y = np.array(pairs).transpose(1, 0, 2)
    delta = (x - y) % p
    z = sinv @ delta % p
    q = (9 * np.sum(z * (H @ z % p), axis=0) + np.sum(x * (sinv @ y % p), axis=0)) % p
    w = sum(c.areas)
    assert q.tolist() == [mod(a * (1 - a / w)) for a in c.areas]
    assert np.all(q)
    # Fingerprint the remote unit face, retaining no arrival or clock label.
    signatures = [[] for _ in range(f)]
    counts = []
    direct = G.copy()
    form = sinv
    for k in range(6):
        nxt = form @ S % p @ hinv % p
        recovered = (
            9 * np.sum(delta * (form @ delta % p), axis=0)
            + np.sum(x * (nxt @ y % p), axis=0)
        ) % p
        assert np.array_equal(recovered, direct.diagonal())
        for sig, value in zip(signatures, recovered, strict=True):
            sig.append(int(value))
        counts.append(len(set(map(tuple, signatures))))
        if counts[-1] == f:
            break
        direct = pt @ direct % p
        form = nxt
    assert counts[-1] == f
    return dict(
        level=level,
        owners=len(c.owners),
        faces=f,
        seam=list(c.seams[edge]),
        blind_bridges=bridges,
        dimension=d,
        calibration=len(echo),
        window=len(raw),
        replay_delay=delay,
        gram_det_mod=det_h,
        shifted_det_mod=det_s,
        signatures_through_order=counts,
        total_area=str(w),
        calibration_mod_sha256=digest(echo),
        late_mod_sha256=digest(raw),
        projected_responses_mod_sha256=digest(q),
    )


def result():
    assert sp.isprime(PRIME)
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest() == loop.MANIFEST
    )
    survey = loop.local()
    assert loop.survey.START in survey["owners"][2]
    local = next(r for r in survey["records"] if r["left"] == 0)
    prefix = list(map(Q, local["returns"]))
    m = loop.moments(prefix)
    assert len(m) == 9
    det = sp.Matrix(5, 5, lambda i, j: m[i + j]).det()
    assert det > 0
    return dict(
        level202_visible_at_least=5,
        level202_moment_det_K_over_9=str(det),
        release="20261203-electric-seams-v1",
        seed=loop.charts.SEED,
        manifest_sha256=loop.MANIFEST,
        level202_manifests=survey["manifests"],
        level202_right_rim=survey["owners"][2],
        level202_left_rim=survey["owners"][0],
        exact=symmetric(),
        prime=PRIME,
        private=[private(n) for n in (1, 2, 3)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(result(), indent=2))
