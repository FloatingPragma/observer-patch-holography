"""Look for an entropy slope invisible to all first and second field moments."""

import json

import numpy as np
from scipy.special import expit

from ...chime import ports
from ...unison_loom import connection, reader, relativity as kg
from ..diamond import fair
from . import read

KEYS = ("L2-826093", *read.larger.KEYS)
CUT = 1  # zero-based first visit on write two, paired with write three


def base(info, opening, m, gain, t):
    """Calibrate from the first openings and the transfers before this cut."""
    network = connection.Mesh(info)
    np.testing.assert_array_equal(m.pair, network.ends)
    x = opening / np.sqrt(12)
    link = reader.pulses(ports.H[m.port], x)
    field = np.zeros_like(link)
    for impulse in gain[:t]:
        link, field = network.step(link, field, impulse)

    def means(impulse):
        U, E = network.step(link, field, impulse)
        return connection.central(E), connection.channels(network.loops(U))

    return means


def tangent(D, g):
    """A joint probability perturbation with unchanged projected mean and covariance."""
    n, k = D.shape
    if n <= k:
        return dict(n=n, width=k)
    U, s, _ = np.linalg.svd(D, full_matrices=False)
    if s[-1] < 1e-10:
        return dict(n=n, width=k, minimum=float(s[-1]))
    P = np.eye(n) - U @ U.T
    support = np.diag(P)
    p = expit(np.log(4) * g)
    slope = -np.log(4) * g
    w = P @ slope
    if np.linalg.norm(w) < 1e-7 or min(support) < 1e-9:
        return dict(
            n=n, width=k, minimum=float(s[-1]), leverage_gap=float(min(support))
        )
    w /= sum(abs(w))
    v = (1 - 2 * p) * w
    Z = (v / support)[:, None] * P
    T = (Z + Z.T) / 2
    np.testing.assert_allclose(T.diagonal(), v, atol=1e-11, rtol=0)
    first = float(abs(D.T @ w).max())
    second = float(abs(D.T @ T @ D).max())
    if max(first, second) > 1e-10:
        raise ValueError("null equations failed")
    # Bound a change implementable by a two-sided cut on the one-sided questions.
    c = 2 / np.pi * np.arcsin(1 / np.sqrt(3))
    limits = (1 + c * np.abs(2 * p - 1)) / (2 * c * p * (1 - p))
    radius = 1 / (abs(w) @ limits + limits @ np.triu(abs(T), 1) @ limits)
    return dict(
        n=n,
        width=k,
        minimum=float(s[-1]),
        leverage_gap=float(min(support)),
        residual=float(np.linalg.norm(P @ slope)),
        slope=float(w @ slope),
        first=first,
        second=second,
        margin=float(radius),
        direction=w.tolist(),
    )


def independent(incidence, edges):
    seen = set()
    subset = []
    for i, e in enumerate(edges):
        rings = set(np.flatnonzero(incidence[e]))
        if len(rings) != 2:
            raise ValueError("two rings required")
        if not (seen & rings):
            seen.update(rings)
            subset.append(i)
    return np.array(subset, dtype=int)


def magnetic(x):
    return (2 * x[..., 1] - 3 * x[..., 3]) / 5


def assemble(inst, edges, q, x, raw):
    """Analytic change from a high-address discrepancy to a low-address one."""
    loops = inst["C"][edges] * inst["sgn"]
    V = inst["sgn"][:, None] * inst["V"]

    def turn(value):
        return fair.turn(raw[None], kg.H * (value * q)[:, None] * loops)

    change = (magnetic(turn(1.0 - x)) - magnetic(turn(-x.astype(float)))) @ V
    return q[:, None] * inst["P"][edges], change


def analysis(info, tape):
    mesh, gain, pre, all_rows = read.collect(info, tape)
    hit = all_rows["t"] == CUT
    data = {k: a[hit] for k, a in all_rows.items()}
    e, q, x, g = (data[k] for k in ("e", "q", "bit", "g"))
    inst = kg.instrument(info)
    chosen = independent(inst["C"], e)
    mean = base(info, tape["lo"][0] - tape["hi"][0], mesh, gain, CUT)
    E, raw = mean(gain[CUT])
    electric, loop = assemble(inst, e, q, x, raw)
    electric2, noisy = assemble(inst, e, q, x, tape["rate"][CUT + 1])
    np.testing.assert_allclose(electric, electric2)
    # Test superposition with a direct product, on the independent subset.
    alt = gain[CUT].copy()
    shift = (1 - 2 * x[chosen]) * q[chosen]
    alt[e[chosen]] += shift
    a, b = mean(alt)
    np.testing.assert_allclose(a - E, alt - gain[CUT], atol=1e-11, rtol=0)
    V = inst["sgn"][:, None] * inst["V"]
    predicted = (1 - 2 * x[chosen]) @ loop[chosen]
    check = (magnetic(b) - magnetic(raw)) @ V
    np.testing.assert_allclose(check, predicted, atol=1e-11, rtol=0)
    rows = []
    for i, edge in enumerate(e):
        rows.append(
            dict(
                edge=int(edge),
                homes=mesh.pair[edge].tolist(),
                sign=int(q[i]),
                initial=int(data["start"][i]),
                lower=int(x[i]),
                final=int(data["end"][i]),
                like=data["u"][i].tolist(),
                z=float(data["z"][i]),
                first=int(gain[CUT, edge]),
                second=int(gain[CUT + 1, edge]),
            )
        )
    tests = {}
    for k in (8, 15):
        tests[f"electric_{k}"] = tangent(electric[:, :k], g)
        tests[f"both_{k}"] = tangent(
            np.column_stack((electric[:, :k], loop[:, :k]))[chosen], g[chosen]
        )
        # Separate conditional reader, fixing the two dephased noisy complex reports.
        tests[f"paired_{k}"] = tangent(
            np.column_stack((electric[:, :k], noisy[:, :k]))[chosen], g[chosen]
        )
    return dict(
        write=CUT + 1,
        choices=rows,
        disjoint=chosen.tolist(),
        error=float(max(abs(check - predicted))),
        tests=tests,
    )


def run(data, extra, large):
    out = {}
    for job in read.jobs(data, extra, large):
        key = job[1]
        if key not in KEYS:
            continue
        _, info, tape = read.extract(job)
        r = analysis(info, tape)
        out[key] = r
        print(
            key,
            len(r["choices"]),
            len(r["disjoint"]),
            [(k, z.get("slope")) for k, z in r["tests"].items()],
            flush=True,
        )
    if set(out) != set(KEYS):
        raise ValueError("incomplete analysis")
    return out


if __name__ == "__main__":
    result = run(**vars(read.parser().parse_args()))
    (read.HERE / "response.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
