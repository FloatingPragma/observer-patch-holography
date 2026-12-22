"""Conditional finite-block certificates. Only the archived gains affect the proof."""

from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt

import numpy as np

from ...chime import memory
from .. import reader

ADDRESSES = ("0", "1", "2", "3", "repeat", "prospective")
HORIZON = 256
DIGITS = 12


def ceilroot(q):
    """Round sqrt(q) upward without float arithmetic."""
    a = isqrt(int(q))
    return a + int(a * a < q)


def geometry(faces):
    # Integer address arithmetics. Verify the ingredients of the triangle bound.
    graph = [[] for _ in range(int(faces.max()) + 1)]
    pairs = np.stack((faces.ravel(), np.roll(faces, 1, axis=1).ravel()), axis=1)
    edges, count = np.unique(np.sort(pairs, axis=1), axis=0, return_counts=True)
    if (count != 2).any() or (edges[:, 0] == edges[:, 1]).any():
        raise ValueError("not a complete triangulation")
    for i, j in edges.tolist():
        graph[i].append(j)
        graph[j].append(i)
    degree = [len(row) for row in graph]
    if set(degree) - {5, 6}:
        raise ValueError("valence")
    radius = 0
    for i in range(len(graph)):
        dist = [-1] * len(graph)
        dist[i] = 0
        queue = deque([i])
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if dist[v] < 0:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        if min(dist) < 0:
            raise ValueError("disconnected")
        radius = max(radius, sum(r * d for r, d in zip(degree, dist)))
    return edges.tolist(), degree, Q(radius, sum(degree))


def means(J, edges, degree):
    """Bound |x| and |p| means at every partially applied ideal layer.

    Work in area-rescaled variables using a common exact integer denominator.
    """
    n = len(degree)
    x = [0] * n
    p = [0] * n
    scale = 1
    xmax = pmax = 0
    factors = [30 // r for r in degree]
    for row in J.tolist():
        for opening in (True, False):
            p = [a * 30 for a in p]
            pmax *= 30
            for i, j in edges:
                diff = x[i] - x[j]
                p[i] -= factors[i] * diff
                p[j] += factors[j] * diff
                pmax = max(pmax, abs(p[i]), abs(p[j]))
            if opening:
                for delta, (i, j) in zip(row, edges, strict=True):
                    if delta:
                        p[i] += 6 * scale * delta * factors[i]
                        p[j] -= 6 * scale * delta * factors[j]
                        pmax = max(pmax, abs(p[i]), abs(p[j]))
            x = [a * 30 for a in x]
            xmax *= 30
            scale *= 30
            if opening:
                x = [3 * a + b for a, b in zip(x, p)]
                xmax = max(3 * xmax, max(map(abs, x)))
                p = [3 * a for a in p]
                pmax *= 3
                scale *= 3
    return (xmax + scale - 1) // scale, (pmax + scale - 1) // scale


def variances(degree, radius, s, T):
    v = Q(3, 2)
    a = v + s * T
    common = 6 * (v * (1 + Q(T * T, 9)) + s * T / 2) / sum(degree)
    vx = 2 * radius + 4 * a / 3 + common
    vp = v + 6 * a + Q(2, 9) * (v + 9 * a) + 3 * s / 2
    pointer = max(Q(1), vp + 1 / (2 * s), 4 * (v + 9 * a) / 3 + 1 / s)
    return vx, vp, pointer


def exponent(offset, variance):
    # exp(-x) <= 2^(-10x/7). The first four terms of exp(7/10) exceed 2.
    return int(Q(10 * max(0, offset) ** 2, 14) / variance)


def upper(value):
    """The inequalities are exact. Round only the displayed upper limits outward."""
    return float(np.nextafter(float(value), np.inf))


def limits(degree, radius, s, T, mu_x, mu_p, gates, pointers):
    """Select powers of two with exact comparisons. Retain the previous budget."""
    vx, vp, vreport = variances(degree, radius, s, T)
    shift = ceilroot(mu_x**2 + mu_p**2)

    def fock(bits):
        d = 1 << bits
        b = min(256, exponent(isqrt(d) - shift, vx + vp + 1))
        # sqrt(reject) <= 2 * 2^(-floor(b/2)) for a two-corner operation.
        norm = Q(6 * gates, 1 << (b // 2)) + Q(2 * len(degree), 1 << min(d, 256))
        return b, min(2, norm)

    bits = 1
    while fock(bits)[1] > Q(1, 2**32):
        bits += 1
    b, norm = fock(bits)
    size = 1
    while True:
        c = min(256, exponent(size - max(2 * mu_x, mu_p), vreport))
        prob = Q(2 * pointers, 1 << c)
        if prob <= Q(1, 2**64):
            break
        size *= 2
    return (
        bits,
        size,
        norm,
        prob,
        dict(
            X_variance_ceil=int(-(-vx // 1)),
            P_variance_ceil=int(-(-vp // 1)),
            report_variance_ceil=int(-(-vreport // 1)),
            heterodyne_exponent=b,
            pointer_exponent=c,
            previous_qubit_bound=min(2, upper(fock(bits - 1)[1])),
            bound_at_two_levels=float(fock(1)[1]),
        ),
    )


def witness(address):
    log, tape = reader.read(address)
    T = log["passes"]
    if T > HORIZON:
        return dict(address=address, timeout=True, passes=T)
    J = reader.verify(log, tape)[0]
    faces = np.array(log["faces"])
    edges, degree, radius = geometry(faces)
    assert edges == memory.chart(log)[0].tolist()
    mu_x, mu_p = means(J, edges, degree)
    n, e = len(degree), len(edges)
    s = Q(1, 3 * (1 + log["level"]))
    gates = T * (2 * e + n) + int(np.count_nonzero(J))
    pointers = T * (3 * e + n)
    bits, R, norm, tail, proof = limits(
        degree, radius, s, T, mu_x, mu_p, gates, pointers
    )
    # Independent empirical check of the finite alphabet on the archived floats.
    Y = (tape["lo"] + tape["hi"]) / 2
    D = (tape["lo"] - tape["hi"]) * np.sqrt(float(s)) / 2
    P, Z = tape["rate"], tape["close"]

    def bins(a):
        return np.floor(np.clip(a, -R, R) * 2**DIGITS).clip(
            -R * 2**DIGITS, R * 2**DIGITS - 1
        )

    def rounded(a):
        return (bins(a) + 0.5) / (2**DIGITS)

    tails = sum(int(np.count_nonzero((a < -R) | (a >= R))) for a in (Y, D, P, Z))
    err = max(float(np.max(abs(a - rounded(a)))) for a in (Y, D, P, Z))
    split = (
        rounded(Y) + rounded(D) / np.sqrt(float(s)),
        rounded(Y) - rounded(D) / np.sqrt(float(s)),
    )
    assert np.array_equal(split[0] > split[1], tape["lo"] > tape["hi"])
    # A bounded reading sensitive to the first active drive.
    flux = [0] * n
    for (i, j), a in zip(edges, J[0].tolist()):
        flux[i] += a
        flux[j] -= a
    norm2 = sum(Q(6 * a * a, r) for a, r in zip(flux, degree))
    if not norm2:
        raise ValueError("empty opening impulse")
    C = ceilroot(n / norm2)
    weight = np.array(flux) / np.sqrt(np.array(degree) / 6) / float(norm2)
    # Total tail probability <= 2^-64, hence its square root <= 2^-32.
    second = proof["report_variance_ceil"] + mu_p**2
    bias = C * (
        Q(1, 2 ** (DIGITS + 1)) + (ceilroot(second) + R) * Q(1, 2**32) + R * norm
    )
    per_bin = (2 * R * 2**DIGITS + 1).bit_length()
    return dict(
        address=address,
        seed=log["seed"],
        passes=T,
        timeout=False,
        homes=len(faces),
        corners=n,
        edges=e,
        transactions=gates,
        pointers=pointers,
        source=log["records_sha256"],
        tape=sha256((reader.ROOT / address / "pass.npz").read_bytes()).hexdigest(),
        absolute_mean_bounds=[mu_x, mu_p],
        average_path_bound=str(radius),
        qubits_per_corner=bits,
        report_radius=R,
        bits_per_bin=per_bin,
        single_copy_bits=pointers * per_bin + gates,
        trace_norm_upper=upper(norm),
        ideal_tail_upper=upper(tail),
        finite_flag_or_tail_upper=upper(tail + norm / 2),
        **proof,
        archive_tail_bins=tails,
        archive_max_bin_error=err,
        naive_split_ties=int(np.count_nonzero(bins(tape["lo"]) == bins(tape["hi"]))),
        first_rate=dict(
            ideal_expectation=1,
            finite_expectation_error_upper=upper(bias),
            archive=float(P[0] @ weight),
            rounded_archive=float(rounded(P[0]) @ weight),
        ),
    )


def uniform(level, H=HORIZON):
    """Any allowed load path on the same enrollment, stopped or censored at H."""
    log, _ = reader.read(str(level))
    edges, degree, radius = geometry(np.array(log["faces"]))
    s = Q(1, 3 * (1 + level))
    e = len(edges)
    gates = H * (3 * e + len(degree))
    mu_x = ceilroot(4 * H * H * e)
    mu_p = ceilroot(25 * (H + 1) ** 2 * e)
    bits, R, norm, tail, proof = limits(degree, radius, s, H, mu_x, mu_p, gates, gates)
    per_bin = (2 * R * 2**DIGITS + 1).bit_length()
    return dict(
        level=level,
        horizon=H,
        qubits_per_corner=bits,
        report_radius=R,
        pointer_bits=per_bin,
        single_copy_bits=gates * (per_bin + 1) + 1,
        trace_norm_upper=upper(norm),
        ideal_tail_upper=upper(tail),
        finite_flag_or_tail_upper=upper(tail + norm / 2),
        **proof,
    )


def audit():
    return dict(
        quantization_bits=DIGITS,
        horizon=HORIZON,
        paths=[witness(key) for key in ADDRESSES],
        any_path_through_horizon=[uniform(L) for L in range(4)],
    )
