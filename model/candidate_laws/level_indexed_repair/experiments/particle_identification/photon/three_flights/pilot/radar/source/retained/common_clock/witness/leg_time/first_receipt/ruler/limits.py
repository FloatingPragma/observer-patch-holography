"""Bound the infinite-dose work ruler on any completion of the enrolled contacts."""

from collections import deque
from fractions import Fraction
from itertools import pairwise
from math import isqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

PRECISION = 1 << 44
FIRST = ((62737, 62742), (62742, 62739), (62739, 62748), (62742, 62737), (62737, 62832))
OPENING = ((62737, 62742), (62742, 62737), (62737, 62832), (62832, 62737))


def geometry(experiments):
    chart = run_path(
        str(experiments / "particle_identification/energy/recoil/sphere.py")
    )
    source = (
        experiments
        / "particle_identification/photon/three_flights/pilot/radar/source/retained"
    )
    ruler = run_path(str(source / "common_clock/witness/leg_time/read.py"))
    guide = ruler["load"](source / "guide.json.gz")
    phase = ruler["load"](source / "common_clock/witness/phase.json.gz")
    routes = {
        str(sector): tuple(
            pairwise(
                ruler["J"]["surveyed_path"](guide[f"{sector}/1/vacant/2/0"], sector, 1)
            )
        )
        for sector in (2, 4)
    }
    routes["return"] = tuple(
        pairwise(ruler["LOCAL"]["R"]["free_path"](phase["1/4/2/189"]["bare"], 1950))
    )
    assert [len(routes[k]) for k in ("2", "4", "return")] == [17, 25, 48]
    return chart, routes


def patch(chart, drain, routes, radius):
    active = {v for path in routes.values() for edge in path for v in edge}
    assert not any(drain(u // 2) for u in active)
    fringe = active.copy()
    for _ in range(radius):
        fringe = {
            v for u in fringe for v in chart(u) if v not in active and not drain(v // 2)
        }
        active.update(fringe)
    labels = sorted(active)
    ix = {u: i for i, u in enumerate(labels)}
    n = len(labels)
    near = np.empty((n, 3), dtype=np.int32)
    for i, u in enumerate(labels):
        doors = chart(u)
        assert len(doors) == len(set(doors)) == 3 and u not in doors
        for j, v in enumerate(doors):
            near[i, j] = ix.get(v, n if drain(v // 2) else n + 1)
    return ix, near


def conductance(near):
    n = len(near)
    assert near.shape == (n, 3) and np.all((0 <= near) & (near <= n + 1))
    src, d = np.where(near < n)
    mat = coo_matrix((np.ones(len(src)), (src, near[src, d])), shape=(n, n)).tocsc()
    assert not (mat.T != mat).nnz
    return mat


def grounded_tree(near, outlets):
    n = len(near)
    parent = np.full(n, -1, dtype=np.int32)
    roots = np.flatnonzero(outlets)
    queue = deque(roots.tolist())
    parent[roots] = n
    order = []
    while queue:
        u = queue.popleft()
        order.append(u)
        for v in near[u]:
            if v < n and parent[v] < 0:
                parent[v] = u
                queue.append(int(v))
    if len(order) != n:
        raise ValueError("Each tested site must reach a retained ground.")
    return parent, order


def certificate(near, degree, tree, column, source, target, dose):
    """Exact residual from a rounded dipole, with a feasible tree flow for its defects."""
    n = len(near)
    assert column.dtype == np.int64 and np.abs(column).max() < 1 << 56
    assert len(column) == n + 2 and not column[n:].any()
    laplacian = degree * column[:n] - column[near].sum(axis=1)
    residual = -laplacian
    residual[source] += PRECISION
    residual[target] -= PRECISION
    # Variational lower energy 2b'v-v'Lv = b'v+residual'v.
    lower = int(column[source] - column[target]) * PRECISION + sum(
        int(a) * int(b) for a, b in zip(column[:n], residual, strict=True)
    )
    assert sum(abs(int(v)) for v in residual) < 1 << 62
    parent, order = tree
    error = 0
    for u in reversed(order):
        flux = int(residual[u])
        error += flux * flux
        if parent[u] != n:
            residual[parent[u]] += flux
    lo = Fraction(lower, PRECISION**2)
    hi = lo + Fraction(error, PRECISION**2)
    assert 0 < lo <= hi and hi - lo < Fraction(1, 10**12)
    if dose is not None:
        # Every vertex has a path of at most n edges to ground.
        # Cauchy–Schwarz bounds the maximum potential error by sqrt(n*energy).
        point_error = isqrt(n * error) + 1
        adjacent = column[near]
        variation = np.abs(3 * adjacent - adjacent.sum(axis=1, keepdims=True)).max(
            axis=1
        )
        # All homes may start vacant, all three doors participate.
        assert np.all(degree == 3)
        coefficient = (
            sum(map(int, variation))
            + 3 * sum(abs(int(v)) for v in column[:n])
            + 9 * n * point_error
        )
        correction = Fraction(coefficient, 3 * PRECISION * dose)
        lo, hi = lo - correction, hi + correction
        assert lo > 0
    return lo, hi


def price(ix, near, routes, *, complete_cut, dose=None):
    assert dose is None or (dose > 0 and not complete_cut)
    adjacency = conductance(near)
    n = len(ix)
    edges = {tuple(sorted(edge)) for route in routes.values() for edge in route}
    bounds = {}
    for wired in (True, False) if complete_cut else (True,):
        degree = (near <= n + int(wired)).sum(axis=1)
        outlets = (near >= n).any(axis=1) if wired else (near == n).any(axis=1)
        if not outlets.any():
            # A single leaf to ground fixes the arbitrary additive constant.
            # Between two internal sites a dipole sends zero current to this leaf.
            outlets[0] = True
            degree[0] += 1
        tree = grounded_tree(near, outlets)
        lu = splu(diags(degree, format="csc", dtype=float) - adjacency)
        columns = {}
        for site in sorted({u for edge in edges for u in edge}):
            rhs = np.zeros(n)
            rhs[ix[site]] = 1
            proposed = np.rint(PRECISION * lu.solve(rhs))
            assert np.isfinite(proposed).all() and np.abs(proposed).max() < 1 << 55
            rounded = proposed.astype(np.int64)
            columns[site] = np.append(rounded, [0, 0])
        for edge in sorted(edges):
            u, v = edge
            lo, hi = certificate(
                near, degree, tree, columns[u] - columns[v], ix[u], ix[v], dose
            )
            if wired:
                bounds[edge] = [lo, hi]
            else:
                assert bounds[edge][0] <= hi
                bounds[edge][1] = hi
    return {name: length(route, bounds) for name, route in routes.items()}


def length(route, bounds):
    precision = 10**14
    low = high = 0
    for u, v in route:
        lo, hi = bounds[tuple(sorted((u, v)))]
        low += isqrt(lo.numerator * precision**2 // lo.denominator)
        high += 1 + isqrt(hi.numerator * precision**2 // hi.denominator)
    return Fraction(low, precision), Fraction(high, precision)


def summarize(guide, train):
    a, b = guide["2"]
    c, d = guide["4"]
    assert c > b
    slope = (4 / (d - a), 4 / (c - b))
    first = train["first"]
    opening = train["opening"]
    full = guide["return"]
    return {
        "g(optical)": slope,
        "four-leg T/G": (opening[0] * slope[0], opening[1] * slope[1]),
        "five-leg max g": (2 / first[1], 2 / first[0]),
        "48-leg length": full,
        "long return minimum g": (23 / full[1], 23 / full[0]),
        "long guide unexplained minimum": (
            23 - 2 * full[1] / first[0],
            23 - 2 * full[0] / first[1],
        ),
    }


def fixed_limits(experiments, routes, dose=None):
    source = (
        experiments
        / "particle_identification/photon/three_flights/pilot/radar/source/retained"
    )
    clock = run_path(str(source / "common_clock/acquire.py"))
    optics = run_path(str(source / "acquire.py"))
    train = run_path(
        str(
            experiments
            / "collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/acquire.py"
        )
    )
    bank, _, _ = train["LAB"]["WIDE"](52, False)
    names = {
        2 * int(h) + k: 2 * i + k for i, h in enumerate(bank.a.names) for k in (0, 1)
    }
    train_lengths = price(
        names,
        bank.near[:-1],
        {"first": FIRST, "opening": OPENING},
        complete_cut=False,
        dose=dose,
    )
    for width in (12, 13):
        mesh, loc = optics["apparatus"](width)
        optical_lengths = price(
            loc,
            mesh.near[:-1],
            {k: routes[k] for k in ("2", "4")},
            complete_cut=False,
            dose=dose,
        )
        _, guide, loc, _, _ = next(clock["openings"](width))
        return_length = price(
            loc,
            guide.near[:-1],
            {"return": routes["return"]},
            complete_cut=False,
            dose=dose,
        )
        result = summarize(optical_lengths | return_length, train_lengths)
        lo, hi = result["four-leg T/G"]
        if dose is None:
            assert Fraction(20014, 10000) < lo <= hi < Fraction(20017, 10000)
            report(f"guide {width}, train 52", result)
        else:
            print(
                f"All doses at least {dose}, guide {width}, train 52: four-leg lower bound between",
                float(lo),
                float(hi),
                flush=True,
            )
            assert lo > 2 + Fraction(1, 2048)


def report(label, result):
    for name, (lo, hi) in result.items():
        print(label, name, float(lo), float(hi), flush=True)


def main():
    experiments = next(
        p for p in Path(__file__).resolve().parents if p.name == "experiments"
    )
    tool, routes = geometry(experiments)
    fixed_limits(experiments, routes)
    fixed_limits(experiments, routes, 2**18)
    previous = {}
    for radius in (12, 24, 48, 96):

        def bounds(paths):
            ix, near = patch(tool["chart"], tool["drain"], paths, radius)
            return price(ix, near, paths, complete_cut=True)

        guide = bounds(routes)
        train = bounds({"first": FIRST, "opening": OPENING})
        result = summarize(guide, train)
        for name, (lo, hi) in result.items():
            if name in previous:
                oldlo, oldhi = previous[name]
                assert (
                    oldlo - Fraction(1, 10**10)
                    <= lo
                    <= hi
                    <= oldhi + Fraction(1, 10**10)
                )
        previous = result
        report(radius, result)
        lo, hi = result["four-leg T/G"]
        if radius <= 24:
            assert lo < 2 < hi
        elif radius == 48:
            assert Fraction(200049, 100000) < lo <= hi < Fraction(200085, 100000)
        else:
            assert Fraction(20006494, 10**7) < lo <= hi < Fraction(20006502, 10**7)
            assert result["five-leg max g"][1] < Fraction(49, 100)
            assert result["long return minimum g"][0] > Fraction(58717, 100000)
            assert result["long guide unexplained minimum"][0] > Fraction(38068, 10000)
            assert 2 + Fraction(1, 2048) < lo
            # An adjacent pair has 1/3 <= R <= 1. For q >= 10^6 * n
            # the signed-door identity gives |D-R| <= 2/10^6, hence
            # an absolute error below 4/10^6 per square root.
            per_leg = Fraction(4, 10**6)
            delta_upper = (
                guide["4"][1]
                - guide["2"][0]
                + (len(routes["2"]) + len(routes["4"])) * per_leg
            )
            four_lower = train["opening"][0] - len(OPENING) * per_leg
            finite_floor = 4 * four_lower / delta_upper
            assert finite_floor > 2 + Fraction(1, 2048)
            print(
                "For q >= 1000000 times the number of working sites, T/G exceeds",
                float(finite_floor),
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
