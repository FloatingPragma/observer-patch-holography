"""Infer conformal time from independent radar records; hold out routes and launch times."""

import argparse
import hashlib
import math
import numpy as np
from scipy.optimize import lsq_linear
from formation import BANK, CLOCK_BANK, FAMILIES, HERE, T, json_result

KNOTS = np.array([0, 4, 8, 16, 32, 64, 161.0], float)
TRAIN = np.array([1, 3, 5, 7, 10, 14, 18, 25, 33, 42, 54, 65, 78, 90])
HELD = np.array([2, 4, 8, 12, 16, 32, 64, 96, 104, 112])
CUTS = [2, 4, 8, 12, 16, 32, 64, 96]
EPS = math.sqrt(math.log(2 * 3_000_000 / 0.005) / (2 * BANK))
TIME_EPS = math.sqrt(8 * T * math.log(2 * 1_000_000 / 0.005) / (2 * CLOCK_BANK)) / 4


def read(level, family):
    with np.load(HERE / f"L{level}-{family}.npz") as z:
        return {k: z[k] for k in z.files}


def routes(d):
    c = len(d["source"])
    adj = [[] for _ in range(c)]
    for i, (x, y) in enumerate(d["edges"] // 12):
        adj[x].append((y, i))
        adj[y].append((x, i))
    groups = {1: [], 2: []}
    enrolled = {1: 0, 2: 0}
    for x in np.flatnonzero(d["source"] >= 0):
        for y, i in sorted(adj[x]):
            options = [((x, y), (i,))]
            options.extend(((x, y, z), (i, j)) for z, j in sorted(adj[y]) if z != x)
            for path, edges in options:
                k = len(edges)
                enrolled[k] += 1
                if min(d["local_seams"][path[0], 0], d["local_seams"][path[-1], 0]) < 0:
                    continue
                canonical = min(path, path[::-1])
                key = hashlib.sha256(
                    np.array(canonical, dtype="<u4").tobytes()
                ).digest()[0]
                groups[k].append((path, edges, key % 2 == 0))
    return {
        k: dict(
            path=np.array([x[0] for x in rows], int),
            edges=np.array([x[1] for x in rows], int),
            train=np.array([x[2] for x in rows], bool),
            offered=enrolled[k],
        )
        for k, rows in groups.items()
        if rows
    }


def times(d):
    counter = d["calibrated_clock_counts"] / float(4 * CLOCK_BANK)
    return np.vstack((np.zeros(counter.shape[1]), np.cumsum(counter, axis=0))).T


def features(t):
    return np.clip(t[..., None] - KNOTS[:-1], 0, np.diff(KNOTS))


def passage(h, edges, terminal):
    """One physical service per step. The last feature is the probability of completion."""
    future = terminal
    for j in reversed(range(edges.shape[1])):
        p = h[:, edges[:, j]].T
        current = np.empty_like(future)
        current[:, -1] = terminal[:, -1]
        current[:, -1, -1] = 0
        for t in reversed(range(h.shape[0])):
            current[:, t] = current[:, t + 1] + p[:, t, None] * (
                future[:, t + 1] - current[:, t + 1]
            )
        future = current
    return future


def feature_records(h, clock, group, echo):
    route = group["edges"]
    path = group["path"]
    ends = path[:, 0] if echo else path[:, -1]
    stages = np.c_[route, route[:, ::-1]] if echo else route
    w = features(clock[ends])
    terminal = np.concatenate((w, np.ones(w.shape[:2] + (1,))), axis=2)
    received = passage(h, stages, terminal)
    return received[:, :, :-1] - features(clock[path[:, 0]]), received[:, :, -1]


def fetch_echo(h, clock, groups):
    return {k: feature_records(h, clock, g, True) for k, g in groups.items()}


def fit(echo, groups):
    designs = []
    for k, (features_by_route, prob) in echo.items():
        keep = groups[k]["train"] & (prob[:, TRAIN].min(axis=1) > 1 - 1e-7)
        if not keep.any():
            continue
        data = features_by_route[keep][:, TRAIN]
        denom = data.sum(axis=2).mean(axis=1)
        designs.append(
            ((data - data.mean(axis=1, keepdims=True)) / denom[:, None, None]).reshape(
                -1, data.shape[-1]
            )
        )
    matrix = np.concatenate(designs)
    opt = lsq_linear(matrix[:, 1:], -matrix[:, 0], bounds=(1e-5, 1e3), tol=1e-11)
    assert opt.success and np.linalg.matrix_rank(matrix[:, 1:]) == matrix.shape[-1] - 1
    return np.r_[1.0, opt.x]


def dist(values):
    x = np.asarray(values)
    if not x.size:
        return None
    return dict(
        count=int(x.size),
        mean=float(x.mean()),
        median=float(np.median(x)),
        p10=float(np.quantile(x, 0.1)),
        p90=float(np.quantile(x, 0.9)),
    )


def held_echo(echo, groups, beta):
    ans = {}
    for k, (x, prob) in echo.items():
        mask = ~groups[k]["train"]
        intrinsic = x @ beta
        # Only one early radar observation sets each held path's length.
        base = intrinsic[:, 2]
        cases = []
        for t in HELD:
            sel = mask & (prob[:, 2] > 1 - 1e-7) & (prob[:, t] > 1 - 1e-7)
            ratio = intrinsic[sel, t] / base[sel]
            static = x[sel, t].sum(axis=1) / x[sel, 2].sum(axis=1)
            cases.append(
                dict(
                    epoch=int(t),
                    return_time=dist(x[sel, t].sum(axis=1)),
                    fitted_ratio=dist(ratio),
                    constant_ratio=dist(static),
                    outside_one_percent=int(np.sum(abs(ratio - 1) > 0.01)),
                    constant_outside_one_percent=int(np.sum(abs(static - 1) > 0.01)),
                    missing=int(mask.sum() - sel.sum()),
                )
            )
        ans[str(k)] = cases
    return ans


def snapshot(d, group):
    h = d["fixed_cut_range_bank"] / BANK
    rows = []
    for n in CUTS:
        b, z = h[2, group["edges"]], h[n, group["edges"]]
        ok = (np.minimum(b, z) > EPS).all(axis=1)
        if not ok.any():
            continue
        norm = np.sum(1 / b[ok], axis=1)
        ratio = np.sum(1 / z[ok], axis=1) / norm
        lo = np.sum(1 / (z[ok] + EPS), axis=1) / np.sum(1 / (b[ok] - EPS), axis=1)
        hi = np.sum(1 / (z[ok] - EPS), axis=1) / np.sum(1 / (b[ok] + EPS), axis=1)
        rows.append(
            dict(
                epoch=n,
                ratio=dist(ratio),
                unresolved=int((~ok).sum()),
                intersection_99=[float(lo.max()), float(hi.min())],
            )
        )
    return rows


def instantaneous_witness(d, group):
    # For any shape in time, stationarity of the mean conformal travel length
    # on adjacent launches forces b(t)/chi = h(t). Allow a full 1% error in
    # EACH of the two means before deriving a bound on the common ratio.
    h = d["range_bank"] / BANK
    e = group["edges"][:, 0]
    test = ~group["train"]
    results = []
    for t in [3, 7, 11, 15, 31, 63, 95]:
        x, y = h[1, e], h[t, e]  # opportunities 2 and t+1
        ok = test & (x > 0.25) & (y > 0.25)
        if not ok.any():
            continue

        def budget(p):
            low = np.clip(p - EPS, 0, 1)
            high = np.clip(p + EPS, 0, 1)
            return low - 0.01 * (2 - low), high + 0.01 * (2 - high)

        xl, xh = budget(x[ok])
        yl, yh = budget(y[ok])
        low = xl / yh
        high = xh / yl
        ids = np.flatnonzero(ok)

        def witness(j):
            i = ids[j]
            return dict(
                stations=group["path"][i].tolist(),
                edge=int(e[i]),
                native_acceptance=[float(x[i]), float(y[i])],
                allowed_scale_ratio=[float(low[j]), float(high[j])],
            )

        # Test only the simultaneous, well resolved one-hop measurements.
        results.append(
            dict(
                opportunities=[2, t + 1],
                routes=int(ok.sum()),
                intersection=[float(low.max()), float(high.min())],
                lower_witness=witness(int(low.argmax())),
                upper_witness=witness(int(high.argmin())),
            )
        )
    return results


def actual_echo(d, groups):
    mask = d["archival_and_continued_gateway_masks"] != 0
    clock = (
        np.vstack(
            [np.zeros(len(d["source"])), np.cumsum(d["posted_marks"][:, :, 0], axis=0)]
        ).T
        / 4
    )
    out = {}
    for k, g in groups.items():
        hops = np.c_[g["edges"], g["edges"][:, ::-1]]
        rows = []
        for e in [0, 2, 4, 8, 12, 16, 32, 64, 96]:
            tt = np.full(len(hops), e, int)
            alive = np.ones(len(tt), bool)
            limit = 16 if e < 16 else T
            for column in hops.T:
                nxt = np.full(len(tt), T, int)
                hit = np.zeros(len(tt), bool)
                for t in range(e, limit):
                    good = alive & (~hit) & (tt <= t) & mask[t, column]
                    nxt[good] = t + 1
                    hit |= good
                tt = nxt
                alive &= hit
            idx = g["path"][:, 0]
            rows.append(
                dict(
                    launch=e,
                    horizon=limit,
                    returned=int(alive.sum()),
                    started=len(tt),
                    observed_round_trip_in_four_mark_units=dist(
                        (clock[idx, tt] - clock[idx, e])[alive]
                    ),
                )
            )
        out[str(k)] = rows
    return out


def controls():
    rng = np.random.default_rng(4810774)
    base = rng.uniform(0.45, 0.70, size=15)
    groups = {
        1: dict(
            path=np.array([(0, 1)] * 15),
            edges=np.arange(15)[:, None],
            train=np.arange(15) % 2 == 0,
        )
    }
    clock = np.tile(np.arange(T + 1), (2, 1))
    curves = dict(
        static=np.ones(6),
        expanding=np.array([1, 1.04, 1.09, 1.16, 1.24, 1.32]),
        contracting=np.array([1, 0.96, 0.92, 0.87, 0.83, 0.80]),
        small_expansion=np.linspace(1, 1.01, 6),
    )
    out = {}
    for name, a in curves.items():
        b = np.diff(features(clock[0]), axis=0) @ (1 / a)
        h = rng.binomial(BANK, b[:, None] * base) / BANK
        echo = fetch_echo(h, clock, groups)
        beta = fit(echo, groups)
        err = float(np.max(abs((1 / beta) / a - 1)))
        assert err < 0.001
        out[name] = dict(
            injected=a.tolist(), recovered=(1 / beta).tolist(), max_relative_error=err
        )
    h = np.tile(base, (T, 1))
    h[16:, 1::2] *= 0.6
    echo = fetch_echo(h, clock, groups)
    beta = fit(echo, groups)
    rows = held_echo(echo, groups, beta)["1"]
    assert rows[-1]["fitted_ratio"]["median"] > 1.5
    out["changing_material_delay"] = dict(
        recovered=(1 / beta).tolist(), late_held_ratio=rows[-1]["fitted_ratio"]
    )
    return out


def analyze(level, family):
    d = read(level, family)
    g = routes(d)
    clock = times(d)
    echo = fetch_echo(d["range_bank"] / BANK, clock, g)
    beta = fit(echo, g)
    return dict(
        level=level,
        family=family,
        scale=(1 / beta).tolist(),
        routes={
            str(k): dict(
                offered=v["offered"], timed=len(v["path"]), train=int(v["train"].sum())
            )
            for k, v in g.items()
        },
        held_echo=held_echo(echo, g, beta),
        snapshot={str(k): snapshot(d, v) for k, v in g.items()},
        one_hop_all_shape_test=instantaneous_witness(d, g[1]),
        historical_echo=actual_echo(d, g),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = dict(
        knots=KNOTS.tolist(),
        hazard_simultaneous_error=EPS,
        clock_simultaneous_error=TIME_EPS,
        physical_range_units="four native minus records",
        controls=controls(),
        populations=[analyze(level, family) for level, family in FAMILIES],
    )
    json_result("ranging.json", result, parser.parse_args().write)
    print(
        "Verified held radar, evolving returns, snapshot ranges and hidden expansion controls."
    )
