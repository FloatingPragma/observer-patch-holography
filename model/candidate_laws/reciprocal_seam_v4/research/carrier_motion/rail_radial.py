"""Peel measured endpoint returns. Recover the other receiver without its unknown trace."""

import argparse
import json
from fractions import Fraction as F

import numpy as np
import sympy as sy

from . import rail_aperture as ap


def inverse_series(a):
    if not a or a[0] != 1:
        raise ValueError("normalize the source and its sign")
    out = [1]
    for i in range(1, len(a)):
        out.append(-sum(a[k] * out[i - k] for k in range(1, i + 1)))
    return out


def peel(trace, n, memory=1):
    """Outermost first. Returns the diagonal and squared reciprocal couplings."""
    if n < 1 or len(trace) < 2 * n:
        raise ValueError("two samples per layer required")
    diag = []
    links = []
    a = list(trace[: 2 * n])
    for j in range(n):
        b = inverse_series(a)
        diag.append(-b[1])
        if j + 1 < n:
            k = memory - b[2]
            if k <= 0:
                raise ValueError("no positive link to another observable layer")
            links.append(k)
            a = [1] + [-v / k for v in b[3:]]
    return diag, links


def action(d, k, x):
    """Similarity with the symmetric chain. Inward coefficient k, outward one."""
    return [
        h * u + (k[i - 1] * x[i - 1] if i else 0) + (x[i + 1] if i + 1 < len(x) else 0)
        for i, (h, u) in enumerate(zip(d, x, strict=True))
    ]


def waves(d, k, x, count, memory=1):
    old = [0] * len(d)
    for _ in range(count):
        yield x
        old, x = x, [u - memory * v for u, v in zip(action(d, k, x), old, strict=True)]


def readout(d, k, count, memory=1):
    e = [1] + [0] * (len(d) - 1)
    return [x[0] for x in waves(d, k, e, count, memory)]


def decode(d, k, y, memory=1):
    """Infer the entire profile using successive inward rows. No interior readings."""
    if len(y) < len(d):
        raise ValueError("short boundary history")
    prev = [0] * len(d)
    row = list(y[: len(d)])
    x = []
    for j, v in enumerate(d):
        x.append(row[0])
        row, prev = (
            [
                row[t + 1]
                + (memory * row[t - 1] if t else 0)
                - v * row[t]
                - (k[j - 1] * prev[t] if j else 0)
                for t in range(len(row) - 1)
            ],
            row,
        )
    return x


def port(d, k, cross, memory=1):
    # Weighted symmetry. H P_t(J) e0 = e0^T P_t(J) diag(1,k0,k0*k1,...) H^T.
    h = decode(d, k, cross, memory)
    weight = 1
    for j, v in enumerate(k):
        weight *= v
        h[j + 1] = h[j + 1] / weight
    return h


def annihilator(d, k, memory):
    """det(I - z J + memory z² I) via the leading principal determinants."""
    z = sy.Symbol("z")
    prev, cur = sy.Poly(0, z), sy.Poly(1, z)
    for j, v in enumerate(d):
        factor = sy.Poly([memory, -sy.Rational(v), 1], z)
        nxt = factor * cur
        if j:
            nxt -= sy.Poly([sy.Rational(k[j - 1]), 0, 0], z) * prev
        prev, cur = cur, nxt
    coeff = cur.all_coeffs()[::-1]
    assert all(c.is_Integer for c in coeff)
    return list(map(int, coeff))


def extend(start, poly, length):
    order = len(poly) - 1
    if len(start) < order:
        raise ValueError("short seed")
    out = list(start)
    for i in range(len(out), length):
        out.append(-sum(c * out[i - j] for j, c in enumerate(poly[1:], 1)))
    return out


def archived(modes):
    root = ap.MOUNT / ap.RELEASE / "observations" / ap.RUN
    path = root / "face-field/ticks.ndjson"
    assert (
        ap.digest(root / "manifest.json") == ap.ID
        and ap.digest(path) == modes["trace_sha256"]
    )
    out = [[], []]
    prev = None
    with path.open() as f:
        for n, s in enumerate(f):
            row = json.loads(s)
            y = [int(v, 16) for v in row["outward_numerators_hex"]]
            assert row["tick"] == n and [-v for v in y] == [
                int(v, 16) for v in row["peer_numerators_hex"]
            ]
            if prev is not None:
                for l in range(2):
                    out[l].append(y[l] - 9 * prev[l])
            prev = y
    assert n == 3000
    return dict(zip(ap.DATES, out, strict=True))


def make(verify=False):
    modes, edges, faces, taps, shots, p = ap.setup()
    launches = {k: p @ p[taps[k]] for k in ap.DATES}
    g = p.T @ p
    t = 18 * np.eye(len(g), dtype=object) - g
    operators = list(ap.rows(-p[[taps[k] for k in ap.DATES]] @ g, t, 64))
    pilots = {k: np.stack([r @ p[taps[k]] for r in operators]) for k in launches}
    if verify:
        received = ap.independent(edges, faces, launches, 64)
        for k in launches:
            actual = received[k][:, [taps[v] for v in launches]]
            assert np.array_equal(pilots[k], actual)
            pilots[k] = actual
    free = -p.T @ shots["reference"]
    # Portable reconstruction of the two prefixes, independently replaced by
    # the complete unsigned-denominator archive when --verify-mount is passed.
    sample = np.stack(
        [p[[taps[k] for k in launches]] @ v[0] for v in ap.rows(free[None, :], t, 64)]
    )
    target = dict(zip(launches, sample.T.tolist(), strict=True))
    if verify:
        target = archived(modes)
        assert all(
            row == target[k][:64]
            for k, row in zip(launches, sample.T.tolist(), strict=True)
        )
    info = {}
    common = None
    for i, (a, b) in enumerate((("near", "far"), ("far", "near"))):
        src = pilots[a]
        norm = src[0, i]
        same = [F(v, norm) for v in src[:, i]]
        cross = [F(v, norm) for v in src[:, 1 - i]]
        d, k = peel(same, 25, 81)
        e0 = [F(1)] + [F(0)] * 24
        h = port(d, k, cross, 81)
        # Check both transfer functions beyond the calibration prefix.
        for j, v in enumerate(waves(d, k, e0, 64, 81)):
            assert (
                v[0] == same[j]
                and sum(u * w for u, w in zip(h, v, strict=True)) == cross[j]
            )
        poly = annihilator(d, k, 81)
        if common is None:
            common = poly
        assert common == poly
        x = decode(d, k, list(map(F, target[a][:25])), 81)
        both = [[], []]
        for v in waves(d, k, x, 50, 81):
            both[0].append(v[0])
            both[1].append(sum(u * w for u, w in zip(h, v, strict=True)))
        for name, forecast in zip([a, b], both, strict=True):
            assert all(v.denominator == 1 for v in forecast)
            assert (
                extend(list(map(int, forecast)), poly, len(target[name]))
                == target[name]
            )
        info[a] = {
            "predicts": b,
            "launch_sign": int(norm),
            "d": list(map(str, d)),
            "k": list(map(str, k)),
            "first_three_k": list(map(str, k[:3])),
            "uniform_links": len(set(k)) == 1,
            "cross_first_nonzero": next(i for i, c in enumerate(cross) if c),
            "nonzero_cross_coefficients": sum(v != 0 for v in h),
            "initial_profile_nonzero": sum(v != 0 for v in x),
        }
    return {
        "source": {
            k: modes[k]
            for k in [
                "release",
                "run",
                "seed",
                "shot",
                "manifest_sha256",
                "trace_sha256",
                "listeners",
            ]
        },
        "scope": "2a. One normalized signed pilot per receiver and paired cross readings, followed by the first 25 changes at just one receiver. Layer order is return depth. Proper distance requires the extra 2b comparisons.",
        "inputs": {f: ap.digest(ap.SOURCE / f) for f in ap.FILES},
        "calibration": {
            "layers": 25,
            "memory": 81,
            "unit": "increment multiplied by 9 to its visit number",
            "local_used": 50,
            "cross_used": 25,
            "local_withheld": 14,
            "cross_withheld": 39,
        },
        "common_denominator": common,
        "decoders": info,
        "verification": "--verify-mount feeds both Collider pilots and archive. Each direction forecasts the other receiver's entire 3000 changes plus its own remaining 2975. Default checks 64 visits per path.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
