"""Offline OW-13 comparison. Terminal frequencies in, bounds and a fresh release out."""

import cmath
import json
import math
import struct
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

DATA = Path(__file__).resolve().with_name("data")
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
PATH = [
    1557800000 + k for k in (6147, 6144, 4672, 4864, 4352, 6464, 6848, 6851, 6850, 6862)
]
Q = (0, 1, 1, 1, 0, -3)
UNIT = 10**8
# entries in millionths, four lines then two
BOUNDS = {
    "even": (598000, 785000),
    "adjacent": (107000, 167000),
    "same": (81000, 156200),
    "split": (26200, 22200),
}


def require(valid, what):
    if not valid:
        raise ValueError(what)


def read(name):
    return json.loads((DATA / f"{name}.json").read_bytes())


def digest(name):
    return sha256((DATA / f"{name}.json").read_bytes()).hexdigest()


def frames(c, b, counts):
    # The particular lead/port pattern of these ten sites. Test all 28 views.
    near = [(0, 0, 0, 0), (1, -1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1)]
    x = (3728 - b, c, c, c - 2)
    for shift in (0, 1670):
        anchors = near + [
            (3728 + h, 3725 + h, 3724 - abs(h) - shift, 3724 - h) for h in (0, -1, 1)
        ]
        for axis in (1, 2):
            factors = (1, axis, 1)
            for j, anchor in enumerate(anchors):
                delta = [u - v for u, v in zip(x, anchor, strict=True)]
                tri = [
                    u - a * delta[0] for u, a in zip(delta[1:], factors, strict=True)
                ]
                limit = counts[j] if j < 4 else -counts[j]
                candidates = [limit * 2] + [
                    (limit - u) * (2 // a) for u, a in zip(tri, factors, strict=True)
                ]
                twice = (min if j < 4 else max)(candidates)
                base = twice // 2
                vec = [base] + [u + a * base for u, a in zip(tri, factors, strict=True)]
                point = tuple(u + v for u, v in zip(anchor, vec, strict=True))
                require(twice % 2 == 0 and point == x, "receiver inversion")
                held = [
                    max(abs(u - v) for u, v in zip(point, a, strict=True))
                    for a in anchors
                ]
                require(held == counts, "withheld counts")
    return [t - x[0] for t in x[1:]]


def layers(depths):
    free = [0] * (len(depths) + 1)
    result = []
    for i in sorted(range(len(depths)), key=depths.__getitem__):
        slot = max(free[i], free[i + 1])
        if slot == len(result):
            result.append([])
        result[slot].append(i)
        free[i] = free[i + 1] = slot + 1
    return result


def admission(bank):
    guide, world, ruler = map(read, ("guide", "origins", "ruler"))
    require(
        digest("manifest") == PIN
        and all(d["manifest"] == PIN for d in (guide, world, ruler, bank)),
        "v5 manifest",
    )
    require(guide["join_pin"] == world["joined"] == JOIN, "receiver join")
    joins = {k: (pos, raw) for k, pos, raw in world["rows"]}
    require(
        [r["key"] for r in guide["records"]] == PATH == bank["holders"], "ten origins"
    )
    links = {}
    dates = []
    for i, r in enumerate(guide["records"]):
        raw = bytes.fromhex(r["row24"])
        k, c, b, lag, bits = struct.unpack("<IHHBH", bytes.fromhex(r["report"]))
        require(k == PATH[i] and joins[k] == (r["entry"], r["report"]), "origin record")
        require(
            bits & 3 == raw[0]
            and lag == 72
            and (bits >> 10) & 3 == 0
            and (bits >> 14) & 3 == 0,
            "load or ports",
        )
        a, lo, h, s, t = [lag // (3**n) % 3 - 1 for n in range(5)]
        counts = [c, c - a, c - lo, c - h, b, b - s, b - t]
        dates.append(tuple(counts))
        require(
            counts == ruler["counts"][i]
            and frames(c, b, counts) == ruler["receipt_positions"][i],
            "receipt chart",
        )
        for z, p in zip(r["neighbors"], struct.unpack_from("<3H", raw, 8), strict=True):
            if z in PATH and p:
                links[i, PATH.index(z)] = p
    require(
        len(set(dates)) == 6 and all(dates[i] == dates[8 - i] for i in range(4)),
        "aliases",
    )
    depths = [links[i, i + 1] for i in range(9)]
    small = {(i, i + 1): v for i, v in enumerate(depths)} | {(1, 6): 34}
    require(
        links == small | {(v, u): z for (u, v), z in small.items()}, "reciprocal links"
    )
    require(
        depths == ruler["priorities"] == bank["priorities"]
        and layers(depths) == bank["layers"],
        "release layers",
    )
    replies = 0
    for name, homes, plan in (
        ("ten", PATH, layers(depths)),
        ("nine", PATH[:-1], layers(depths[:-1])),
        ("shortcut", [PATH[1], PATH[6]], [[0]]),
    ):
        require(ruler[name]["contacts"] == plan, "clock contacts")
        for trial, i in zip(ruler[name]["trials"], (0, len(homes) - 1), strict=True):
            first = next(t + 1 for t, p in enumerate(plan) if max(i - 1, 0) in p)
            require(
                trial["sites"] == homes
                and trial["sender"] == homes[i]
                and trial["first"] == first
                and trial["period"] == len(plan),
                "sender appointment",
            )
            mirrors = [x for x in homes if x != homes[i]]
            for hit, site in zip(trial["results"], mirrors, strict=True):
                d = abs(i - homes.index(site))
                require(
                    hit["mirror"] == site
                    and d == hit["visits"]
                    and hit["response_first"]
                    == hit["joint_first"]
                    == first + d * len(plan),
                    "echo date",
                )
                require(
                    abs(hit["contrast_at_joint"]) > 0.000647
                    and hit["joint_probability"] > 3.68e-6,
                    "echo margin",
                )
                replies += 1
    return replies


def sign(t):
    return (len(set(t)) == len(t)) * (-1) ** sum(i > j for i, j in combinations(t, 2))


def sectors():
    # Charge layouts. A neutral division here means three positives and one lower per side.
    total = neutral = peak = 0
    for upper in combinations(range(10), 2):
        for lower in combinations([i for i in range(10) if i not in upper], 2):
            field = cost = positives = 0
            divided = False
            for i in range(10):
                label = 4 if i in upper else 5 if i in lower else 1
                field += Q[label]
                cost += field**2
                positives += label == 1
                divided |= positives == 3 and field == 0
            require(field == 0, "charge balance")
            peak = max(peak, cost)
            total += 1
            neutral += divided
    require(
        (total, neutral, peak) == (1260, 720, 172)
        and 4 * peak / 108 + 9 * math.pi / 2 < 21,
        "sector counts",
    )


def colours():
    # Integer columns of every two-determinant partition, modulo swapping triples.
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    cols = []
    for pair in combinations(range(1, 6), 2):
        a = (0, *pair)
        b = tuple(j for j in range(6) if j not in a)
        cols.append(
            {w: sign([w[j] for j in a]) * sign([w[j] for j in b]) for w in words}
        )
    pivots = {}
    for col in cols:
        row = [col[w] for w in words]
        for j, v in pivots.items():
            if row[j]:
                row = [a * v[j] - b * row[j] for a, b in zip(row, v, strict=True)]
        if any(row):
            pivots[next(j for j, a in enumerate(row) if a)] = row
    require(len(words) == 90 and len(pivots) == 5, "colour rank")
    for v in cols:
        both = {w: v[w] + v[w[:4] + w[4:][::-1]] for w in words}
        even = {
            w: sum(
                v[tuple(w[j ^ f[j // 2]] for j in range(6))]
                for f in product((0, 1), repeat=3)
            )
            for w in words
        }
        for u in cols:
            require(
                sum(u[w] * (both[w] - 4 * (w[4] == w[5]) * v[w]) for w in words) == 0,
                "last-pair form",
            )
            require(
                sum(u[w] * (even[w] - 24 * (w[::2] == w[1::2]) * v[w]) for w in words)
                == 0,
                "triple coincidence",
            )
    return cols[0]


def hermitian(rates):
    # Real and imaginary integer parts, in units of 1/(2*UNIT).
    require(
        len(rates) == 16 and all(type(p) is int and 0 <= p <= UNIT for p in rates),
        "16 rates",
    )
    a = [[(0, 0)] * 4 for _ in range(4)]
    for i in range(4):
        a[i][i] = (2 * rates[i], 0)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        m = rates[i] + rates[j]
        x, y = 2 * rates[4 + 2 * k] - m, m - 2 * rates[5 + 2 * k]
        a[i][j], a[j][i] = (x, y), (x, -y)
    return a


def strict_minors(a, n, cut, orientation):
    # All leading principal minors of ±(a − cut I) by integer determinants.
    for size in range(1, n + 1):
        total = imag = 0
        for perm in permutations(range(size)):
            x, y = sign(perm), 0
            for i, j in enumerate(perm):
                s, t = a[i][j]
                s -= cut * (i == j)
                x, y = x * s - y * t, y * s + x * t
            total += x
            imag += y
        require(imag == 0 and total * orientation**size > 0, "terminal bound")


def tomography(bank):
    require(bank["unit"] == UNIT and len(bank["stops"]) == 4, "settings")
    for panel in bank["stops"]:
        for key, limits in BOUNDS.items():
            a = hermitian(panel[key])
            direction = -1 if key == "split" else 1
            for n, bound in zip((4, 2), limits, strict=True):
                # 1e-5 effect error plus 1e-7 rounding in amplitude-form units.
                strict_minors(a, n, 200 * bound + direction * 2020, direction)


def robust(p, leak, cap, target):
    # (sqrt(a)-sqrt(b))^2 > target on the positive branch.
    a = (1 - leak) * p
    b = leak * (cap - p)
    require(
        a - b - target > 0 and (a - b - target) ** 2 > 4 * b * target, "leakage margin"
    )


def prices(bank):
    names = ("steady_floor", "steady_bridge", "steady_end")
    floor, bridge, end = map(read, names)
    require(
        {name: digest(name) for name in names} == bank["calibration"],
        "calibration pins",
    )
    for d in (floor, bridge["chart"], end):
        require(
            all(d[k] == bank[k] for k in ("holders", "priorities", "layers"))
            and d["manifest"] != PIN,
            "matrix alignment",
        )
    cuts = [F(sum(r["minima"]), bridge["unit"]) for r in bridge["divisions"]]
    require(
        [round(x * 10**6) for x in cuts] == [4284052, 4105034, 4284052],
        "separate minima",
    )
    p = [F(x, floor["unit"]) for x in floor["duration"]]
    require(
        floor["sector"] == 6300
        and len(p) == 8
        and p == sorted(p)
        and len(floor["determinant"]) == 4,
        "price order",
    )
    require(
        all(
            abs(x - F(y, UNIT)) <= F(1, UNIT)
            for x, y in zip(p[:4], bank["price"], strict=True)
        ),
        "price transfer",
    )
    tol = F(1, 10000)
    require(
        p[3] + tol < min(cuts) - F("0.200002")
        and p[4] - tol > min(cuts) + F("0.010002"),
        "threshold bracket",
    )
    bottom = F("4.55")
    tested = []
    for row, panel in zip(floor["determinant"], bank["stops"], strict=True):
        rates = [F(t, floor["unit"]) for t in row]
        require(
            all(
                abs(r - F(x, UNIT)) <= F(1, UNIT)
                for r, x in zip(rates[:4], panel["split"][:4], strict=True)
            ),
            "split diagonals",
        )
        tested.append(
            bottom
            - sum(
                (bottom - x + tol) * (r + F("0.000005"))
                for x, r in zip(p, rates, strict=True)
            )
        )
    require(min(tested) > F("4.42"), "joined split")
    require(
        6300 * 21 * (F(2) / (40_000_000 * F("0.000000158"))) ** 21 < F("0.000005"),
        "delay bias",
    )
    for ceiling, r, even, split in (
        ("3.039", "0.040", "0.601", "0.119"),
        ("3.069", "0.075", "0.525", "0.172"),
    ):
        require((F(ceiling) - p[0] + tol) / (p[2] - p[0]) < F(r), "price ceiling")
        robust(F(".785"), F(r), 1, F(even))
        robust(1 - F(".0222"), F(r), 1, 1 - F(split))
    robust(F(".167"), F(".04"), 1, F(".047"))
    robust(F(".1562"), F(".04"), F(".5"), F(".072"))
    require(
        len(end["limits"]) == 12
        and max(r["neutral"] for r in end["limits"]) + 1e-5 < 0.061,
        "neutral lags",
    )
    return end, round(float(min(tested)), 8)


@lru_cache(None)
def correction(field, change):
    # Remove the phase already paid on the active link. d = (old-new)/2.
    g = math.pi / 4
    d = (field**2 - (field + change) ** 2) / 216
    w = math.hypot(g, d)
    phase = cmath.exp(1j * (d - g))
    return phase * (math.cos(w) - 1j * d * math.sin(w) / w), phase * 1j * g * math.sin(
        w
    ) / w


def step(state, layer):
    paid = {}
    for word, z in state.items():
        flux = cost = 0
        for x in word[:-1]:
            flux += Q[x]
            cost += flux**2
        paid[word] = z * cmath.exp(-1j * cost / 108)
    for j in layer:
        out = {}
        for w, z in paid.items():
            a, b = w[j : j + 2]
            if a == b:
                out[w] = z
            else:
                field = sum(Q[x] for x in w[: j + 1])
                stay, move = correction(field, Q[b] - Q[a])
                rev = w[:j] + (b, a) + w[j + 2 :]
                out[w] = out.get(w, 0) + stay * z
                out[rev] = out.get(rev, 0) + move * z
        paid = out
    return paid


def counter(bank, end, split):
    layout = end["rival"]
    require(
        layout == [1, 5, 4, 1, 4, 1, 5, 1, 1, 1] and sum(Q[x] for x in layout[:6]) == 0,
        "neutral control",
    )
    state = {}
    for colours, v in split.items():
        if v:
            it = iter(colours)
            state[tuple(next(it) if x == 1 else x for x in layout)] = v / 6
    require(len(state) == 36, "two triples")

    def hit():
        return math.fsum(
            abs(z) ** 2 for w, z in state.items() if w[-1] <= 3 and w[-1] == w[-2]
        )

    require(hit() == 0, "initial split")
    require(sum(w[-1] == w[-2] % 3 + 1 for w in state) == 18, "cyclic chart")
    for k in range(1, 13):
        state = step(state, bank["layers"][k % 4])
    require(
        abs(math.fsum(abs(z) ** 2 for z in state.values()) - 1) < 1e-11, "released norm"
    )
    same = bank["stops"][1]["same"][:4]
    p = hit()
    require(
        abs(p - end["earlier"] / end["unit"]) < 1e-9
        and min(same) / UNIT + 1e-4 < p < max(same) / UNIT - 1e-4,
        "lag twelve",
    )
    return round(p, 9)


def replay():
    bank = read("lines")
    replies = admission(bank)
    tomography(bank)
    end, limit = prices(bank)
    sectors()
    split = colours()
    return {
        "admitted_origins": len(PATH),
        "projected_sites": 6,
        "receiver_views_per_origin": 28,
        "distinct_echo_trials": replies,
        "layers": bank["layers"],
        "price_per_sweep": [v / UNIT for v in bank["price"]],
        "joined_split_lower_certificate_rounded": limit,
        "four_lines_all_offsets": {k: v[0] / 10**6 for k, v in BOUNDS.items()},
        "signed_dimension": 6300,
        "neutral_split_layouts": 720,
        "fresh_split_one_chart_cycled": 0.5,
        "lower_sharp_three_matches": "0.598 / 3",
        "lower_sharp_three_adjacent_matches": "0.107 / 3",
        "bound_directions": "Strict lower except split, strict upper",
        "price_at_most_3.039": {
            "even": 0.601,
            "adjacent": 0.047,
            "same": 0.072,
            "split": 0.119,
        },
        "after_A_neutral_split_0_to_11_upper": 0.061,
        "after_A_neutral_split_lag_12": counter(bank, end, split),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
