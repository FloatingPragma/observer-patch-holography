"""Observed clock intervals and two conditional geometric bounds."""

import json
from math import cos, sin, acos, sqrt, pi
from unittest.mock import patch as override

import numpy as np
from flint import arb, ctx
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from ...unison_reply import packet
from ..watch import ratio, travel, patch, meeting
from . import clock_runs as main, second_angle as side, loop_runs as loop


def local_angles(brackets):
    def threshold(pair):
        a, b = pair
        if not 0 <= a < b <= 1 or b - a != 2**-22:
            raise ValueError("wrong resolution")
        return arb((a + b) / 2, (b - a) / 2 + 1.0e-9)

    return {
        p: ratio.bounds(5 * (threshold(brackets[p, 0]) + threshold(brackets[p, 2])) - 4)
        for p in ("wait", "near", "side", "far", "loop")
    }


def position(g, faces):
    def matrix(a, b):
        return g[np.ix_(faces[a], faces[b])]

    # Retain the measured cross blocks, checking the idealization explicitly.
    c = 1 / sqrt(5)
    blocks = {}
    for j in (1, 0, 5, 12):
        np.testing.assert_allclose(
            matrix(j, j), np.eye(3) * (1 - c) + c, atol=1e-13, rtol=0
        )
        blocks[str(j)] = matrix(1, j).tolist()
    for j, excluded in ((0, 1), (5, 0)):
        if set(faces[1]) - set(faces[j]) != {excluded}:
            raise ValueError("wrong shared side")
        for index, corner in enumerate(faces[1]):
            limit = -c if corner == excluded else c
            if min(matrix(1, j)[index]) < limit - 1e-13:
                raise ValueError("nearer angle bound")
    if matrix(1, 12).max() > -c + 1e-13:
        raise ValueError("antipode")
    for a, b, target in (
        (1, 0, sqrt(5) / 3),
        (1, 5, sqrt(5) / 3),
        (1, 12, -1),
        (0, 5, 1 / 3),
    ):
        angle = matrix(a, b).sum() / sqrt(matrix(a, a).sum() * matrix(b, b).sum())
        np.testing.assert_allclose(angle, target, atol=1e-13, rtol=0)
        blocks[f"{a}-{b}"] = angle
    return blocks


def calibration():
    info = json.loads(patch.CHART.read_bytes())
    gram = np.array(info["gram"])
    with np.load(patch.DATA, allow_pickle=False) as data:
        faces = packet.unpack(data, "sweep-0")[0]["faces"]
    routes = {}
    writes = 0
    for source in (main, side, loop):
        for case, (key, (i, t, h)) in zip(source.cases(), source.load(), strict=True):
            name, p, j, k = case
            if name != key or faces != i["faces"]:
                raise ValueError("chart or address")
            writes += len(h)
            # No sign is supplied to the path reader.
            r = meeting.forecast(i, {ch: t[ch] for ch in ("lo", "hi", "lab")})
            if r["V"]["home"] != 9 or r["ledger"]["V"]["origin"] != 1:
                raise ValueError("wrong endpoints")
            legs = r["V"]["legs"]
            if routes.setdefault(p, legs) != legs:
                raise ValueError("path changed")
    return dict(
        chart=packet.digest(patch.CHART),
        receipts=[packet.digest(s.BOOK) for s in (main, side, loop)],
        blocks=position(gram, faces),
        routes=routes,
        writes=writes,
    )


def constraints(c):
    losses = {}
    for p in ("near", "side", "far"):
        loss = travel.lost(c["wait"], c[p], 2)
        if len(loss) != 1 or not loss[0][0] <= 0 <= loss[0][1]:
            raise ValueError("unexpected clock outcome")
        losses[p] = loss[0]
    e = max(max(abs(a), abs(b)) for a, b in losses.values())
    u = arb(1) / 100
    # Unit vectors with half sum of squared norm C and half difference S.
    C = (1 + arb(5).sqrt() / 3) / 2
    S = 1 - C
    v2 = 4 * S + C
    cost = (4 * S + C / 3) / (1 + (1 - u * v2).sqrt())
    improvement = (1 - u * v2).sqrt() * 3 / (2 + 3 * u) * (
        (4 * S + 2 * C) / 6 - C / 30
    ) - cost
    if not improvement > arb(".09"):
        raise ValueError("no strict gain")
    # Difference of cosines between the better neighbour and opposite patch.
    # Entry error on a cross block scales by at most 1/minimum squared norm.
    delta = arb("1e-12")
    h = (1 + 2 / arb(5).sqrt()) / 3 - delta
    gap = 1 / arb(5).sqrt() - delta * (1 + 1 / h)
    B = arb(8).sqrt().sinh() / arb(8).sqrt()
    return dict(
        loss=losses,
        epsilon=e,
        near_gain_coefficient=ratio.bounds(improvement)[0],
        centre_radius_upper=ratio.bounds((arb(e) / (2 * improvement)).sqrt())[1],
        placement_cosine_gap=ratio.bounds(gap)[0],
        jacobi_upper=ratio.bounds(B)[1],
        patch_radius_upper=ratio.bounds((arb(e) * B / gap).sqrt())[1],
        direct=direct(c, B, gap),
        loop=loop_constraint(c),
    )


def direct(c, B, gap):
    """Allow an arbitrary split of the two wall periods at the far end."""
    bands = {p: travel.lost(c[p], c["far"], 3) for p in ("near", "side")}
    if any(len(b) != 1 or not b[0][0] <= 0 <= b[0][1] for b in bands.values()):
        raise ValueError("review new angle data")
    e = arb(max(b[0][1] for b in bands.values())) / 2
    x = arb(8).sqrt()
    delta = arb("1e-10")
    j = arb("1.0001")
    if not 1 + delta * x.cosh() < j or not x * x.cosh() / x.sinh() + delta < 3:
        raise ValueError("oscillator bound")
    v = 8 + 2 * j
    first = 12 - (9 - 3 * j) / 2
    second = arb("1.04") * v * (3 + j) / (2 * (1 + (1 - v / 100).sqrt()) ** 2)
    cost = arb("14.5")
    A = gap / B
    if not (first + second < cost and (A - cost / 100) / 100 > e):
        raise ValueError("radius branch")
    small = 2 * e / (A + (A**2 - 4 * cost * e).sqrt())
    return dict(
        near_minus_far=bands,
        half_upper=ratio.bounds(e)[1],
        error_coefficient=ratio.bounds(first + second)[1],
        common_split_upper=ratio.bounds((e / A).sqrt())[1],
        unequal_far_upper=ratio.bounds(small.sqrt())[1],
    )


def loop_constraint(c):
    """Face centres at arbitrary, but transferable, local clock offsets."""
    first = triangle(c, arb(11) / 4, arb("0.1"))
    limit = arb("0.0061")
    if not max(first["far_radius_upper"], first["short_radius_upper"]) < limit:
        raise ValueError("cannot narrow radius")
    first["refined"] = triangle(c, arb(121) / 50, limit)
    return first


def triangle(c, k, radius):
    inside = travel.lost(c["loop"], c["near"], 3)
    if len(inside) != 1 or not inside[0][0] <= 0 <= inside[0][1]:
        raise ValueError("new loop reading")
    x = (2 * k).sqrt()
    far = x * (x / 2).cosh() / (x / 2).sinh() - k
    if not ((-x * 2 / 5).exp() < arb(5).sqrt() / 3 and (-x * 3 / 5).exp() < arb(1) / 3):
        raise ValueError("duration or angle range")
    # v² ≤ R²(2k+2/T²) ≤ 18R² throughout either trial.
    if not k <= arb(11) / 4:
        raise ValueError("trial parameter too large")
    v = 18 * radius**2
    correction = k * radius**2 + (1 + k * radius**2) * v / (1 + (1 - v).sqrt()) ** 2
    gain = k - x * (1 + correction)
    if not gain > 0 or not far > 0:
        raise ValueError("overlapping bounds")

    def error(p):
        band = travel.lost(c["wait"], c[p], 3)
        if len(band) != 1 or not band[0][0] <= 0 <= band[0][1]:
            raise ValueError("unexpected duration")
        return band[0]

    short_error = max(-error("near")[0], -error("side")[0], inside[0][1])
    return dict(
        loop_minus_near=inside,
        far_deficit=ratio.bounds(far)[0],
        short_gain=ratio.bounds(gain)[0],
        far_radius_upper=ratio.bounds((arb(error("far")[1]) / (2 * far)).sqrt())[1],
        short_radius_upper=ratio.bounds((arb(short_error) / (2 * gain)).sqrt())[1],
    )


def geodesic(R, k, theta, duration=1.0):
    """Numerical illustration only. State here is that of the proposed metric."""
    p0 = R * np.array([1.0, 0.0])
    p1 = R * np.array([cos(theta), sin(theta)])
    t = np.linspace(0, duration, 81)

    def ode(t, Y):
        x, v = Y[:2], Y[2:4]
        r2 = (x * x).sum(0)
        d = 1 - (v * v).sum(0)
        N = (1 + k * R**2) / (1 + k * r2)
        return np.vstack((v, 2 * k * d * x / (1 + k * r2), N * np.sqrt(d)))

    def ends(a, b):
        return np.r_[a[:2] - p0, b[:2] - p1, a[4]]

    initial = np.vstack(
        (
            p0[:, None] + (p1 - p0)[:, None] * t / duration,
            (p1 - p0)[:, None] / duration + np.zeros_like(t),
            t,
        )
    )
    sol = solve_bvp(ode, ends, t, initial, tol=1e-9, max_nodes=5000)
    if not sol.success:
        raise ValueError(sol.message)
    return float(sol.y[4, -1])


def example(R):
    theta = acos(sqrt(5) / 3)
    k = brentq(lambda w: geodesic(R, w, theta) - 1, 0, 4)
    alt = brentq(lambda w: geodesic(R, w, pi) - 1, 0, 3.5)

    def leg(t):
        return geodesic(R, alt, theta, t)

    short = brentq(lambda t: leg(t) + leg(2 - t) - 2, 1.01 * 2 * R * sin(theta / 2), 1)
    return dict(
        R=R,
        k=k,
        near=geodesic(R, k, theta),
        opposite=geodesic(R, k, pi),
        far_deficit=2 * (1 - geodesic(R, k, pi)),
        central_rate=1 + k * R**2,
        unequal_near=dict(
            k=alt,
            opposite=geodesic(R, alt, pi),
            equal_near=leg(1),
            short_time=short,
            long_time=2 - short,
            short_proper=leg(short),
            long_proper=leg(2 - short),
            loop_excess=2 * (geodesic(R, alt, acos(1 / 3)) - 1),
        ),
    )


def read_extra(source):
    # The frozen side.brackets() temporarily aliases first.BOOK, which also
    # changes the digest of its parent. Verify the archives before rebinding.
    verified = list(source.load())
    with override.multiple(
        main,
        journey=source.journey,
        BOOK=source.BOOK,
        cases=source.cases,
        load=lambda: iter(verified),
    ):
        return main.brackets()


def report():
    brackets = {**main.brackets(), **read_extra(side), **read_extra(loop)}
    with ctx.workprec(128):
        c = local_angles(brackets)
        result = constraints(c)
    return dict(
        archive=calibration(),
        thresholds={f"{p}-{j}": a for (p, j), a in brackets.items()},
        cosine=c,
        comparison=result,
        illustrations=[example(r) for r in (0.10, 0.05)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
