"""Compare local splitting and home-referenced work on translated neutral stars."""

import argparse
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import hadamard
from scipy.sparse import diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from ...experiments.star_source import chart
from ...row_26.free_attraction.dipole.release import projective_line

HERE = Path(__file__).resolve().parent
RATE = 1 / 18
T = 8 * RATE
KAPPA = 6 * RATE / pi
COUNT = 256


def require(test, detail):
    if not test:
        raise ValueError(detail)


def places():
    g, back, mask = chart.archive(chart.LEVEL)
    adj = chart.enroll_graph(g, mask)
    _, components = connected_components(adj, directed=False)
    home = chart.panel(g, back, mask)[0]
    points = chart.flat_patch(g, back, home, 16)
    eligible = np.flatnonzero(mask.all(axis=1) & (components == components[home]))

    def star(i):
        return {int(i), *map(int, g[i])}

    def order(i):
        return sha256(("Level 4 sign bank " + str(i)).encode()).digest()

    reserved = star(home)
    sources = []
    for owner in sorted(eligible, key=order):
        if not reserved.intersection(star(owner)):
            sources.append(int(owner))
            reserved.update(star(owner))
        if len(sources) == COUNT:
            break
    require(len(reserved) == 4 * (COUNT + 1), "Overlapping source stars")
    stocks = reserved - star(home)
    probes = [
        i
        for i in points
        if mask[i].all()
        and not stocks.intersection(star(i))
        and star(i) <= points.keys()
        and components[i] == components[home]
    ]
    # A common ordering of oriented arms. Parallel translations use only
    # the same honeycomb sublattice, so no physical tip reversal is required.
    arms = []
    for x in probes:
        s = 1 if points[x][0] % 3 == 0 else -1
        arms.append(
            [
                next(
                    int(k)
                    for k in g[x]
                    if tuple(np.subtract(points[k], points[x])) == (s * a, s * b)
                )
                for a, b in chart.E
            ]
        )
    ids = {points[k]: i for i, k in enumerate(probes)}
    triples = []
    for i, h in enumerate(probes):
        for j, x in enumerate(probes):
            v = np.subtract(points[x], points[h])
            if h == x or any(v % 3):
                continue
            k = ids.get(tuple(np.add(points[x], v)))
            if k is not None:
                r2 = round(float(np.dot(chart.xy(v), chart.xy(v))))
                triples.append((i, j, k, r2))
    require(len(probes) == 124 and len(triples) == 632, "Translated probe set changed")
    return g, mask, sources, probes, np.array(arms), np.array(triples), home, points


def voltages(g, mask, sources, probes, arms, *, complete=False):
    """Solve n unit-response fields on the entire component, then superpose."""
    adj = chart.enroll_graph(g, mask)
    _, comp = connected_components(adj, directed=False)
    ids = np.flatnonzero(comp == comp[sources[0]])
    require(
        all(comp[k] == comp[ids[0]] for k in [*probes, *sources]), "Disconnected assay"
    )
    lap = (diags(adj.sum(axis=1).A1) - adj).tocsr()
    free = ids[1:]
    lu = splu(lap[free][:, free].tocsc())
    v = np.zeros((len(g), len(sources)))
    rhs = np.zeros_like(v)
    rhs[sources, np.arange(len(sources))] = 3
    rhs[sources[-1], :] -= 3
    for a in range(0, len(sources), 8):
        v[free, a : a + 8] = lu.solve(rhs[free, a : a + 8])
    require(np.max(abs(lap @ v - rhs)) < 1e-9, "Gauss response failed")
    fields = v[probes, None, :] - v[arms]
    fields -= fields.mean(axis=2, keepdims=True)
    require(np.max(abs(fields.sum(axis=1))) < 1e-9, "Charge on receiver")
    # Independent native realization. Each positive hub carries three colour
    # tips and each negative hub a single weak lower. Probe disjointness makes
    # the effect of replacing the three tips by the hub exactly local.
    require(len(sources) % 2 == 0, "Each source needs a compensating hub")
    dense = np.tile([1, -1], len(sources) // 2)
    sparse = np.zeros(len(sources), dtype=int)
    sparse[0], sparse[1] = 1, -1
    for sign in (dense, sparse, -dense, -sparse):
        demands = [
            (int(x), q)
            for y, s in zip(sources, sign, strict=True)
            if s
            for x, q in ([(y, -3)] if s < 0 else [(k, 1) for k in g[y]])
        ]
        phi = chart.potentials(adj, sources, demands)
        require(
            np.max(abs(fields @ sign - (phi[probes, None] - phi[arms]))) < 1e-9,
            "Tip preparation differs from hub response",
        )
    return v if complete else fields


def susceptibility():
    """Weak polarization from the isolated four-stock ground line."""
    gap0 = 1 + 8 * RATE
    split = sqrt(gap0**2 + 3)
    gap = (gap0 + split) / 2
    outer = (1 - gap0 / split) / 2
    return 4 * outer / gap


def populations(fields):
    """One isolated star per copy, with arms in parallel order."""
    basis = np.diag([1.5 + 3 * RATE, *([2.5 + 11 * RATE] * 3)])
    basis[0, 1:] = basis[1:, 0] = [-0.5, 0.5, -0.5]
    h = np.broadcast_to(basis, (*fields.shape[:-1], 4, 4)).copy()
    h[..., np.arange(1, 4), np.arange(1, 4)] += T * fields
    return np.linalg.eigh(h)[1][..., 1:, 0] ** 2


def locked(fields):
    """All source words and their reversals, with no selected orientation."""
    f = fields.transpose(0, 2, 1)
    norm = np.linalg.norm(f, axis=2)
    unit = np.divide(
        f, norm[..., None], where=(norm > 1e-12)[..., None], out=np.zeros_like(f)
    )
    coeff = T / sqrt(6)

    def bank(x):
        return x.reshape(len(x), -1)

    def compare(a):
        return bank(a) @ bank(f).T / f.shape[1]

    angular = coeff * compare(unit)
    polar = -T * compare((populations(f) - populations(-f)) / 2)
    weak = susceptibility() * coeff**2 * compare(f)
    local = coeff * np.mean(norm, axis=1)
    require(np.max(abs(np.diag(angular) - local)) < 1e-10, "Angular normalization")
    # Directly use the separate four-stock eigensystem on representative
    # home and test fields. Check work from charge probabilities in both.
    for i in range(min(5, len(f))):
        a, b = f[i, i % f.shape[1]], f[i + 5, i % f.shape[1]]

        def work(exposure):
            _, u = projective_line(a * exposure, RATE)
            return -T * float(u[1:, 0] ** 2 @ b)

        eps = 1e-5
        forecast = susceptibility() * coeff**2 * float(a @ b)
        require(
            abs((work(eps) - work(-eps)) / (2 * eps) - forecast) < 1e-8,
            "Independent ground derivative",
        )
        require(
            abs(work(1) + T * float(populations(a) @ b)) < 1e-10, "Finite-exposure work"
        )
    return dict(local=local, home_angular=angular, home_ground=polar, weak_ground=weak)


def bank_result(fields, triples, dense):
    n = fields.shape[2]
    codes = hadamard(n)[1:]
    require(np.all(codes.sum(axis=1) == 0), "Charge imbalance")
    f = fields @ codes.T
    read = locked(f)
    chi = susceptibility()
    flat = fields.reshape(len(fields), -1)
    predicted = chi * T**2 / 6 * (n / (n - 1)) * (flat @ flat.T)
    require(
        np.max(abs(predicted - read["weak_ground"])) < 1e-10,
        "Hadamard covariance differs from field sum",
    )
    if not dense:
        # One uniformly selected pair, with random polarity. Relative to
        # the dense bank the covariance is exactly 2/n. Compute the local
        # mean magnitude independently from every unordered pair.
        i, j = np.triu_indices(n, 1)
        sparse = []
        for a in fields:
            diff = a[:, i] - a[:, j]
            sparse.append(T / sqrt(6) * np.linalg.norm(diff, axis=0).mean())
            reference = chi * T**2 / 6 * (diff**2).sum(axis=0).mean()
            require(
                abs(reference - predicted[len(sparse) - 1, len(sparse) - 1] * 2 / n)
                < 1e-10,
                "Pair covariance differs",
            )
        read = dict(local=np.array(sparse), weak_ground=predicted * 2 / n)
    h, x, y, r2 = triples.T
    report = {}
    for name, value in read.items():
        delta = value[x] - value[y] if value.ndim == 1 else value[h, x] - value[h, y]
        rows = []
        for lo, hi in ((1, 4), (4, 16), (16, 64)):
            values = delta[(lo <= r2) & (r2 < hi)]
            rows.append(
                dict(
                    r_min=sqrt(lo),
                    r_below=sqrt(hi),
                    lines=len(values),
                    positive=int(sum(values > 1e-10)),
                    negative=int(sum(values < -1e-10)),
                    mean=float(values.mean()),
                    rms=float(np.sqrt((values**2).mean())),
                )
            )
        report[name] = rows
    return report


def angular_test():
    # The angular mean of the vector field jumps at a single star.
    # A positive scalar magnitude retains a nonzero exterior mean.
    theta = 2 * pi * np.arange(2048) / 2048
    unit = np.column_stack((np.cos(theta), np.sin(theta)))
    y = np.array([2.0, 1.0])
    home = -y / (y @ y)
    rays = []
    for radius in (0.5, 1, 2, 3, 4, 8, 16):
        ray = radius * unit - y
        field = ray / (ray * ray).sum(axis=1)[:, None]
        response = float(home @ field.mean(axis=0))
        expected = float(home @ home) if radius**2 < y @ y else 0.0
        require(abs(response - expected) < 1e-12, "Angular shell identity")
        rays.append(
            dict(
                radius=radius,
                covariance=response,
                local_mean=float(np.linalg.norm(field, axis=1).mean()),
            )
        )
    # Same-area radial quantiles of a finite source. An angularly uniform
    # isotropic shell at d has the exact angular weight 1/d².
    shell = np.sqrt((np.arange(4096) + 0.5) / pi)
    samples = []
    for r in (1, 2, 4, 8, 16, 32, 64):
        price = float(np.sum(1 / shell[(r < shell) & (shell <= 2 * r)] ** 2))
        samples.append(dict(radius=r, octave=price))
    return dict(
        single_star=rays,
        uniform_plane_octave=2 * pi * log(2),
        finite_uniform_disk=samples,
    )


def hole_test(radius, fraction, order=112):
    """Differentiate a work comparison with the same circular exclusion at both samples.

    The uniform source annulus is r/8 < d < 8r. Outside r-e < d < r+e
    the complete angular integral contributes the same constant or zero
    throughout the sample interval. Only this band has to be integrated.
    """
    r = float(radius)
    e = fraction * r
    require(0 < e < 7 * r / 8, "Hole outside the source annulus")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    phase = pi / 2 * nodes[:, None]
    d = r + e * np.sin(phase)
    radial = e * np.cos(phase) * pi / 2 * weights[:, None]
    cut = np.arccos((r * r + d**2 - e * e) / (2 * r * d))
    theta = (pi - cut) * (1 + nodes) / 2 + cut
    # Double the upper half of the angular integral. Include the source
    # area factor d. Both receivers see the same sign for a given source.
    area = radial * d * (pi - cut) * weights
    u, v = d * np.cos(theta), d * np.sin(theta)
    home_x, home_y = -u / d**2, -v / d**2
    dx, dy = r - u, -v
    length_sq = dx**2 + dy**2
    grad = home_x / length_sq - 2 * dx * (home_x * dx + home_y * dy) / length_sq**2
    trace_free = float((area * grad).sum())

    def fixed_hole(x):
        band = (area * (home_x * (x - u) + home_y * dy) / ((x - u) ** 2 + dy**2)).sum()
        return 2 * pi * log(8 * r / (r + e)) + band

    step = r * 1e-5
    same_hole = float((fixed_hole(r + step) - fixed_hole(r - step)) / (2 * step))
    whole = pi * log((r - step) / (r + step)) / step
    require(
        abs(r * trace_free + pi) < 1e-8
        and abs(r * (same_hole - trace_free)) < 1e-8
        and abs(r * (whole - 2 * same_hole)) < 1e-8,
        "Contact term mismatch",
    )
    return dict(
        radius=r,
        fixed_hole_radius=e,
        trace_free_gradient=trace_free,
        fixed_hole_work_difference=same_hole,
        full_work_difference=whole,
    )


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(x) for k, x in v.items()}
    if isinstance(v, list):
        return [rounded(x) for x in v]
    if isinstance(v, float):
        return 0.0 if abs(v) < 1e-12 else float(format(v, ".10g"))
    return v


def run():
    meta = chart.manifest()
    g, mask, sources, probes, arms, triples, home, points = places()
    near = sorted(
        [
            (float(np.linalg.norm(chart.xy(points[k]))), k)
            for k in sources
            if k in points
        ]
    )[:2]
    compact = [sources.index(k) for _, k in near]
    samples = {}
    for label, trial in (("registered", mask), ("full", np.ones_like(mask))):
        fields = voltages(g, trial, sources, probes, arms)
        block = fields[:, :, compact]
        block -= block.mean(axis=2, keepdims=True)
        samples[label] = dict(
            dense=bank_result(fields, triples, True),
            sparse=bank_result(fields, triples, False),
            compact_pair=bank_result(block, triples, True),
        )
    rho = COUNT / (len(g) * sqrt(3) / 4)
    return rounded(
        dict(
            meta=meta,
            reference_home=home,
            source_hubs=sources,
            compact_hubs=[k for _, k in near],
            translated_homes=probes,
            charts=samples,
            lines=len(triples),
            rate=RATE,
            susceptibility=susceptibility(),
            homogeneous_plane_octave=2
            * pi
            * log(2)
            * rho
            * KAPPA**2
            * susceptibility(),
            controls=angular_test(),
            hole_gradient=[hole_test(r, e) for r in (1, 4, 16) for e in (0.125, 0.5)],
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(
            data == (HERE / "star-response.json").read_text(), "Different star response"
        )
        print("Verified translated angular and home-polarized probes on both charts")
    else:
        print(data, end="")
