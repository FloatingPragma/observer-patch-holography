"""Test all release words up to the first costly exchange by a finite invariant."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, lcm
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_12.three_regions.measure import (
    HOST,
    MANIFESTS,
    OLD,
    PROBE,
    Calendar,
    Direct,
    Meter,
    enrollment,
    prepare,
    require,
    separate_positions,
    twin,
)
from ..weak_partner_binding.measure import incidence

HERE = Path(__file__).resolve().parent
PROGRAM = HERE / "impulses.json"
BRIDGE = (0, 16)


def ceiling_root(x):
    require(x >= 0, "squared norm")
    scale = 10**12
    y = isqrt(int(x * scale**2))
    return F(y + (y * y < x * scale**2), scale)


def impulse_response(c, initial, final, events, offsets):
    """Exact forward c3 map. One common denominator, all assignment columns."""
    n = len(final)
    offsets = offsets.astype(object)
    final = final.astype(object)
    E = np.zeros((n, len(c.D.T)), dtype=object)
    B = np.zeros((n, len(c.area)), dtype=object)
    den = 1
    Bunit = lcm(*(x.numerator for x in c.area)) * 3
    gains = np.array([int(Bunit / (3 * x)) for x in c.area], dtype=object)
    require(
        all(3 * a * b == Bunit for a, b in zip(c.area, gains, strict=True)), "Face gain"
    )
    last = len(events) - 1
    for t in range(-last, last + 1):
        if t <= 0:
            E -= den * (initial.astype(object) @ events[-t])
        if t == 0:
            E += den * offsets
        if t >= 0:
            E += den * (final @ events[t])
        if t != last:
            B = B * Bunit - (E @ c.C) * gains
            E = (3 * Bunit) * E + B @ c.C.T
            B = 3 * B
            den *= 3 * Bunit
    return E, B, den


def norm2(c, E, B):
    result = []
    A = lcm(*(x.denominator for x in c.area)) * 3
    w = np.array([int(x * A) for x in c.area], dtype=object)
    for e, b in zip(E, B, strict=True):
        result.append(F(int(A * (e @ e) + b @ (w * b) - (A // 3) * (e @ (c.C @ b))), A))
    return result


def charges(key):
    pos, sector, i = key
    q = np.zeros(80, dtype=int)
    q[list(OLD)] = 1
    for j, u in enumerate(pos):
        q[u] = -3 * (sector if j == i else 1 - sector)
    q[PROBE] = -3 * sector
    return q


def closed_prefix(s, raw, weight, subset):
    """All zero-cost returns of the internal bridge leave the same profile."""
    byword = {tuple(raw[j]): weight[j] for j in subset}
    require(len(byword) == len(subset), "Distinct signed assignments")
    for word, k in byword.items():
        y = list(word)
        y[0], y[16] = y[16], y[0]
        require(byword[tuple(y)] == k, "Stationary bridge weights")
    require(BRIDGE in list(nx.bridges(s.graph)), "A true bridge")
    require(nx.is_connected(s.graph.subgraph(OLD)), "Connected initial body")
    for u, v in s.edges:
        if u in OLD and v in OLD:
            continue
        if not {u, v}.isdisjoint(OLD):
            x = set(OLD) ^ {u, v}
            if not nx.is_connected(s.graph.subgraph(x)):
                require(len(x) == 9, "Disconnection preserves cardinality")


def barrier(s, raw, keys, weights, grad, err, sector, calendar):
    sub = [j for j, k in enumerate(keys) if k[1] == sector]
    weight = [weights[k] for k in keys]
    closed_prefix(s, raw, weight, sub)
    N = sum(weight[j] for j in sub)

    def avg(f):
        return sum(weight[j] * f(j) for j in sub) / N

    gmin = avg(lambda j: F(int(grad[j] @ grad[j]), 18 * s.meter.den**2))
    excess = avg(lambda j: err[j]) / 18
    residual = ceiling_root(18 * excess)
    rows = []
    cheap = []
    fixed = []
    bad = []
    for col, (a, b) in enumerate(s.edges):
        delta = raw[:, b] - raw[:, a]
        if not np.any(delta[sub]):
            fixed.append((a, b))
            continue
        disconnect = False
        if (a in OLD) != (b in OLD):
            rest = set(OLD) ^ {a, b}
            disconnect = not nx.is_connected(s.graph.subgraph(rest))
        d2 = avg(lambda j, delta=delta: F(int(delta[j]) ** 2))
        g = avg(
            lambda j, delta=delta, col=col: F(
                int(delta[j]) * (2 * int(grad[j, col]) + int(delta[j]) * s.meter.den),
                18 * s.meter.den,
            )
        )
        # Every wait. Complete the square in the electric coordinate.
        tol = residual * ceiling_root(d2) / 9
        if (a, b) == BRIDGE:
            require(g == 0 and not np.any(calendar.C[col]), "Zero bridge")
            tol = F(0)
        else:
            require(g > tol, "A possible cheap exit")
        rows.append((a, b, disconnect, g, g - tol, g + tol))
        if disconnect and a != PROBE and b != PROBE:
            x = a if a in OLD else b
            for j in sub:
                if raw[j, x] != 1:
                    continue
                inc = F(
                    int(delta[j])
                    * (2 * int(grad[j, col]) + int(delta[j]) * s.meter.den),
                    18 * s.meter.den,
                )
                upper = inc + ceiling_root(err[j]) / 9
                if upper < 0:
                    bad.append((j, a, b, upper))
        # Compare the separately minimized endpoint after a given swap.
        effective = F(
            int(s.meter.exact[a, a] + s.meter.exact[b, b] - 2 * s.meter.exact[a, b]),
            s.meter.den,
        )
        free = g - (1 - effective) * d2 / 18
        if disconnect and free < 0:
            cheap.append([a, b, str(free)])
    require(
        all(set(e).isdisjoint(OLD) for e in fixed),
        "No neutral escape of an unresolved site",
    )
    if sector:
        require(all(PROBE not in e for e in fixed), "Charged probe escape")
    positive = sorted((r for r in rows if r[4] > 0), key=lambda r: r[4])
    winner = positive[0]
    require(
        winner[2] and winner[5] < positive[1][4],
        "Isolate cheapest immediate disconnection",
    )
    require(winner[:2] == ((10, 11) if sector else (1, 3)), "Reproduce pilot")
    x = winner[1] if winner[1] in OLD else winner[0]
    require(
        avg(lambda j: F(int(raw[j, x] == 1))) == F(2, 3), "Nonzero separating colour"
    )
    require(len(fixed) + len(rows) == len(s.edges) == 105, "All gateways")
    return {
        "probe_raw": -3 * sector,
        "weight": N,
        "assignments": len(sub),
        "gradient_mean": str(gmin),
        "released_work": str(gmin + excess),
        "released_work_decimal": round(float(gmin + excess), 12),
        "residual_norm_upper": str(residual),
        "inactive_edges": len(fixed),
        "internal_zero": BRIDGE,
        "first_costly_exchange": winner[:2],
        "gradient_peak": str(winner[3]),
        "threshold_interval": [str(x) for x in winner[4:]],
        "interval_decimal": [round(float(x), 12) for x in winner[4:]],
        "other_first_moves_at_least": str(positive[1][4]),
        "fraction_separating_a_colour": "2/3",
        "cheaper_relaxed_disconnections": cheap,
        "resolved_colour_negative_count": len(bad),
        "resolved_colour_example": ([*bad[0][:3], str(bad[0][3])] if bad else None),
        "columns": [
            "a",
            "b",
            "disconnect",
            "gradient",
            "uniform_lower",
            "uniform_upper",
        ],
        "seams": [[*r[:3], *map(str, r[3:])] for r in rows],
    }


def raw_control(s, c, raw, keys, weights, offsets):
    """The original unshaped source followed by the same release meter."""
    results = []
    for sector, col, wait in [(0, s.order[1, 3], 4), (1, s.order[10, 11], 3)]:
        sub = [j for j, k in enumerate(keys) if k[1] == sector]
        a, b = s.edges[col]
        w = [weights[keys[j]] for j in sub]
        E, B, den = impulse_response(
            c,
            np.zeros(9, dtype=int),
            raw[sub][:, OLD],
            np.zeros((wait + 1, 9, len(s.edges)), dtype=int),
            offsets[sub],
        )
        u = 6 * E - B @ c.C.T

        def change(i, j, a=a, b=b, den=den, u=u, col=col):
            delta = int(raw[j, b] - raw[j, a])
            return F(delta * (delta * 3 * den + int(u[i, col])), 54 * den) + F(
                delta * s.base[col], 9
            )

        inc = sum(
            q * change(i, j) for i, (j, q) in enumerate(zip(sub, w, strict=True))
        ) / sum(w)
        require(inc < 0, "Raw radiation control")
        results.append(
            {
                "sector": sector,
                "edge": [a, b],
                "wait": wait,
                "change": str(inc),
                "decimal": round(float(inc), 12),
            }
        )
    return results


def run(archive, ldc):
    graph = enrollment(archive)
    c = Calendar(graph, archive)
    m = Meter(graph)
    native = twin.columns(ldc)
    s = Direct(graph, m, native, HOST, (0, 9))
    signed = prepare(s)
    weights, fields, _ = separate_positions(s, signed)
    require(
        all(np.array_equal(charges(k), c.D @ fields[k] + s.q) for k in fields),
        "Field versus tag",
    )
    for a, b in product(range(6), repeat=2):
        (h,) = native["repair"][a][b]
        require(
            (
                h["left"],
                h["right"],
                h["changeThirds"],
                h["amplitudeHalves"],
                h["collar"],
            )
            == (a, b, 0, 2, None),
            "Primary identity",
        )
    keys = sorted(fields)
    raw = np.stack([charges(k) for k in keys])
    offsets = np.array([fields[k] for k in keys])
    word = json.loads(PROGRAM.read_text())
    require(tuple(word["sites"]) == OLD, "Aperture order")
    imp = np.array(word["impulses"], dtype=int)
    require(
        imp.shape == (11, 9, 27) and np.all(imp[:, 0] == imp[:, 2]), "Paired programme"
    )
    events = imp @ c.C.T
    require(not np.any(events @ c.D.T), "Only circulation")
    E, B, den = impulse_response(c, s.q[list(OLD)], raw[:, OLD], events, offsets)
    require(
        np.array_equal(E @ c.D.T, den * (raw.astype(object) - s.q)), "Closed reference"
    )
    grad = raw @ m.exact @ incidence(s.edges, len(graph))
    require(
        np.array_equal(grad @ c.D.T, m.den * raw.astype(object))
        and not np.any(grad @ c.C),
        "Gradients",
    )
    excess = E * m.den + den * (np.array(s.field, dtype=object) - grad)
    R = norm2(c, excess, B * m.den)
    err = [x / (den * m.den) ** 2 for x in R]
    require(min(err) >= 0 and max(err) < F(1, 400), "Residual radiation ceiling")
    require(
        all(
            x == r + int(g @ g) * den**2
            for x, r, g in zip(
                norm2(c, E * m.den + den * np.array(s.field, dtype=object), B * m.den),
                R,
                grad,
                strict=True,
            )
        ),
        "Work splitting",
    )
    sectors = [barrier(s, raw, keys, weights, grad, err, t, c) for t in (0, 1)]
    controls = raw_control(s, c, raw, keys, weights, offsets)
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": c.digest,
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["reader_sha256"],
        "programme_sha256": sha256(PROGRAM.read_bytes()).hexdigest(),
        "controlled_intervals": 20,
        "raw_norm_upper": str(ceiling_root(max(err))),
        "residual_history_sha256": sha256(repr(err).encode()).hexdigest(),
        "spectator_primaries": 36,
        "sectors": sectors,
        "unshaped_controls": controls,
        "history_columns": [
            "weak_positions",
            "probe_lower",
            "minority_index",
            "raw_residual_norm_upper",
        ],
        "histories": [
            [*k, str(ceiling_root(r))] for k, r in zip(keys, err, strict=True)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = json.loads(json.dumps(run(args.archive, args.ldc)))
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(obj, indent=2) + "\n")
    else:
        require(obj == json.loads(path.read_text()), "Changed readings")
    print(obj["raw_norm_upper"], obj["unshaped_controls"])
    for sector in obj["sectors"]:
        print({k: v for k, v in sector.items() if k != "seams"})
