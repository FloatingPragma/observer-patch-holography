"""Exact five-observer comparisons. Run with --verify or print a fresh result."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
PAIRS = ["".join(p) for p in combinations("01234", 2)]
LOCAL = ["01", "12", "23", "34"]
EXAMPLE = ["01", "03", "04", "13", "14", "23", "24"]
IDENTITY = s.eye(10)
L = s.Matrix([[int(i in p) for p in PAIRS] for i in "01234"])
B = s.Matrix.hstack(*L.nullspace())
DUAL = (B.T * B).inv() * B.T


def require(condition):
    if not condition:
        raise ValueError("inconsistent comparison or failed control")


def read_bank(data):
    words = data["words"]
    require([r["uppers"] for r in words] == PAIRS)
    flux = s.Matrix([r["twice_flux"] for r in words])
    exterior = {r["work_x144"] - sum(x * x for x in r["twice_flux"]) for r in words}
    require(len(exterior) == 1)
    field = s.diag(*(flux.row(j).dot(flux.row(j)) / 144 for j in range(10)))
    odd = {}
    for a, b in PAIRS:
        moved = data["swaps"][a + b]
        perm = s.zeros(10)
        for j, word in enumerate(PAIRS):
            dest = "".join(sorted(word.translate(str.maketrans(a + b, b + a))))
            k = PAIRS.index(dest)
            require(moved[j] == dest)
            require(
                list(flux.row(k) - flux.row(j))
                == [
                    6 * ((a in dest) - (a in word)) if int(a) <= x < int(b) else 0
                    for x in range(4)
                ]
            )
            perm[k, j] = 1
        odd[a + b] = (IDENTITY - perm) / 2
        require(L * odd[a + b] * B == s.zeros(5))
    launches = []
    for source, ranks in zip(data["births"], [(35, 37), (9, 37), (9, 36)], strict=True):
        by_coin = {coin: s.zeros(10, 1) for coin in product(range(2), repeat=2)}
        for ((r, i), (t, j)), word, sign in source["records"]:
            v = by_coin[i, j]
            k = PAIRS.index(word)
            require((r, t) == ranks and abs(sign) == 1 and v[k] == 0)
            v[k] = s.Rational(sign, 2)
        v = by_coin[0, 0]
        require(
            v.dot(v) == 1
            and L * v == s.zeros(5, 1)
            and all(w == v for w in by_coin.values())
        )
        launches.append(v)
    return field, exterior.pop(), odd, launches


def sharp(field, odd):
    costs = list(field.diagonal())
    table = {}
    for move_set, menu in [("adjacent", LOCAL), ("all", PAIRS)]:
        lower = {}
        for i, word in enumerate(PAIRS):
            lower[word] = [
                p
                for p in menu
                if (IDENTITY - 2 * odd[p])[:, i].dot(s.Matrix(costs)) < costs[i]
            ]
        table[move_set] = dict(
            descents=lower, minima=[p for p in PAIRS if not lower[p]]
        )
    require(all(costs[PAIRS.index(p)] == min(costs) for p in table["all"]["minima"]))
    return table


def flag_bank(odd, launches):
    modes, flags = [], []
    for launch, keep in zip(launches, ["01", "11", "10"], strict=True):
        probs = {}
        for a, b in product("01", repeat=2):
            u = launch
            for side, bit in [("01", a), ("34", b)]:
                u = (odd[side] if bit == "1" else IDENTITY - odd[side]) * u
            probs[a + b] = str(u.dot(u))
            if a + b == keep:
                modes.append(u)
        flags.append(probs)
    require(
        [row[tag] for row, tag in zip(flags, ["01", "11", "10"])] == ["3/4", "1", "3/4"]
    )
    return modes, flags


def mean(h, u):
    return s.cancel((u.H * h * u)[0] / (u.H * u)[0])


def report(u, field, odd):
    return dict(
        electric=str(mean(field, u)), odd={p: str(mean(q, u)) for p, q in odd.items()}
    )


def pulse(h, u, q):
    # On real inputs every real symmetric work reading interpolates exactly.
    swapped = (IDENTITY - 2 * q) * u
    delta = mean(h, swapped) - mean(h, u)
    quarter = (IDENTITY - q + s.I * q) * u
    require(
        ((IDENTITY - q - s.I * q) * quarter - u).expand().is_zero_matrix
        and (L * quarter).expand().is_zero_matrix
    )
    require(mean(h, quarter) == mean(h, u) + delta / 2)
    return delta, quarter


def gap_test(values):
    a, b, c = sorted(values)
    gap = (b - a) / (c - a)
    return {
        "fraction": str(gap),
        "within_rounding": bool(s.Rational(411, 6953) <= gap <= s.Rational(413, 6951)),
    }


def closure(odd, menu):
    # Real and imaginary components of the skew generators in a real doublet basis.
    generators = [s.I * DUAL * odd[p] * B for p in menu]
    basis = []
    rows = {}

    def add(m):
        v = list(map(s.re, m)) + list(map(s.im, m))
        for j, row in sorted(rows.items()):
            if v[j]:
                v = [x - v[j] * y for x, y in zip(v, row)]
        j = next((i for i, x in enumerate(v) if x), None)
        if j is not None:
            rows[j] = [x / v[j] for x in v]
            basis.append(m)

    for g in generators:
        add(g)
    # Appending independent brackets advances this queue until closure.
    for x in basis:
        for g in generators:
            add(x * g - g * x)
    return len(basis)


def sector_audit(field, odd, modes):
    # Necessary condition for an eigenvector of the uncompressed work operator.
    leak = L * field * B
    ceiling = B.cols - leak.rank()
    tags = {}
    for a, b in product(range(2), repeat=2):
        condition = s.Matrix.vstack(
            L, odd["01"] - a * IDENTITY, odd["34"] - b * IDENTITY
        )
        tags[str(a) + str(b)] = [
            10 - condition.rank(),
            10 - condition.col_join(L * field).rank(),
        ]
    result = dict(stationary_ceiling=ceiling, flag_dimensions_before_after=tags)
    if ceiling == 0:
        return result
    u = s.Matrix.hstack(*modes)
    require(ceiling == u.rank() == 3 and L * field * u == s.zeros(5, 3))
    # Could a different basis on that three-space give a missed triple?
    # Solve the linear invariance conditions for *all* real exchange gains.
    project = u * (u.T * u).inv() * u.T
    require(project * field * u == field * u)
    constraint = s.Matrix.hstack(
        *[((IDENTITY - project) * odd[p] * u).reshape(30, 1) for p in PAIRS]
    )
    basis = s.Matrix.hstack(*constraint.nullspace())
    result["invariant_gain_basis_in_pair_order"] = [
        [int(x) for x in col] for col in basis.columnspace()
    ]
    require(basis.cols == 5 and all(x.is_Integer for x in basis))
    work_forms = []
    for column in basis.columnspace():
        h = sum((j * odd[p] for j, p in zip(column, PAIRS)), s.zeros(10))
        vals = [mean(h, v) for v in modes]
        require(h * u == u * s.diag(*vals))
        require(all(h * odd[p] == odd[p] * h for p in ["01", "34"]))
        work_forms.append(list(map(str, vals)))
    require(all(field * odd[p] == odd[p] * field for p in ["01", "34"]))
    result["exchange_weights_per_basis_vector"] = work_forms
    return result


def settings(field, odd, modes):
    # A mask is stationary only if each of the three actual flag rays is stationary
    # on the entire ten-word space. Do not discard leakage into a fourth direction.
    counts = Counter()
    separated = []
    h = field
    prev = 0
    for i in range(1024):
        mask = i ^ (i >> 1)
        if i:
            p = PAIRS[(mask ^ prev).bit_length() - 1]
            h = h + odd[p] if mask & (mask ^ prev) else h - odd[p]
        prev = mask
        energies = [mean(h, u) for u in modes]
        if any(h * u != e * u for u, e in zip(modes, energies)):
            counts["mixing"] += 1
            continue
        counts[str(len(set(energies)))] += 1
        if len(set(energies)) != 3:
            continue
        enabled = [p for j, p in enumerate(PAIRS) if mask & (1 << j)]
        reverse = 2 * field + len(enabled) * IDENTITY - h
        rates = []
        for u, e in zip(modes, energies):
            effects = {}
            for p in PAIRS:
                delta, quarter = pulse(h, u, odd[p])
                change_even = mean(reverse, quarter) - mean(reverse, u)
                effects[p] = [str(delta), str(2 * change_even)]
            rates.append({"work": str(e), "full_swap_odd_even": effects})
        projection = DUAL * h * B
        # Certify if a flag gives a global minimum, and if its direction is unique.
        e0 = min(energies)
        x = s.Symbol("x")
        poly = (projection - e0 * s.eye(5)).charpoly(x).as_poly()
        # Real roots by self-adjointness in the Gram metric.
        lower = poly.count_roots(-s.oo, 0) - 1
        separated.append(
            dict(
                enabled=enabled,
                tags=rates,
                gap=gap_test(energies),
                distinct_below_lowest_tag=int(lower),
                characteristic=str(s.factor(projection.charpoly(x).as_expr())),
            )
        )
    return {
        "stationary_multiplicity": dict(counts),
        "triples": separated,
        "sector_audit": sector_audit(field, odd, modes),
    }


def compare(raw):
    require(raw["fixture"] == sha256((HERE / "fixture.json").read_bytes()).hexdigest())
    readings = {}
    for bank in ("tree", "balanced"):
        field, outside, odd, launches = read_bank(raw[bank])
        modes, flags = flag_bank(odd, launches)
        readings[bank] = dict(
            sharp=sharp(field, odd),
            common_exterior_x144=outside,
            **settings(field, odd, modes),
        )
    require(readings["tree"]["sector_audit"]["stationary_ceiling"] == 0)
    require(not readings["tree"]["triples"])
    require(len(readings["balanced"]["triples"]) == 4)
    # On the same exchange graph the two disjoint upper pairs are local minima
    # of a planted (non-additive) table. One of the two has strictly higher cost.
    planted = sharp_test_control(odd)
    require(planted == ["01", "34"])
    rank = closure(odd, LOCAL)
    restricted = closure(odd, ["01", "34"])
    require((rank, restricted) == (25, 2))
    h = field + sum((odd[p] for p in EXAMPLE), s.zeros(10))
    probe = []
    for u, p in zip(modes, ["12", "12", "23"], strict=True):
        delta, v = pulse(h, u, odd[p])
        mixed = sum(u[i] ** 2 * h[i, i] for i in range(10)) / u.dot(u)
        tags = [
            s.cancel((w.T * v)[0] * (v.H * w)[0] / (w.dot(w) * u.dot(u))) for w in modes
        ]
        require(sum(tags) == 1)
        probe.append(
            dict(
                pair=p,
                quarter_tag_probabilities=list(map(str, tags)),
                initial=report(u, field, odd),
                quarter=report(v, field, odd),
                initial_work=str(mean(h, u)),
                change=str(delta / 2),
                recorded_order_work=str(mixed),
            )
        )
    require([r["change"] for r in probe] == ["3/8", "-3/8", "-3/8"])
    require(
        all(not r["gap"]["within_rounding"] for r in readings["balanced"]["triples"])
    )
    return dict(
        banks=readings,
        flag_probabilities=flags,
        example=EXAMPLE,
        probes=probe,
        adjacent_rank=rank,
        outer_rank=restricted,
        planted_minima=planted,
        planted_gap=gap_test([s.Integer(v) for v in [1, 207, 3477]]),
    )


def sharp_test_control(odd):
    cost = s.Matrix([0] + [2] * 8 + [1])
    return [
        p for i, p in enumerate(PAIRS) if all((q * cost)[i] <= 0 for q in odd.values())
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    source = (HERE / "columns.json").read_bytes()
    result = compare(json.loads(source))
    result["columns_sha256"] = sha256(source).hexdigest()
    text = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.verify:
        require(text == (HERE / "readings.json").read_text())
        print("Exact work comparisons reproduced")
    else:
        print(text, end="")
