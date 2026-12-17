"""V5 OW-14. Standalone Python 3.10+ replay of matched records and terminal means."""

import json
from cmath import exp, phase
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, combinations, pairwise, permutations
from math import cos, hypot, pi, sin
from pathlib import Path
from struct import unpack, unpack_from

DATA = Path(__file__).resolve().parent / "data"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
HOMES = [
    1557800000 + j for j in (6147, 6144, 4672, 4864, 4352, 6464, 6848, 6851, 6850, 6862)
]
G = pi / 4
UNIT = 10**9


def require(ok, label):
    if not ok:
        raise ValueError(label)


def read(name, digest):
    raw = (DATA / (name + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == digest, name)
    return json.loads(raw)


def check(values, saved):
    require(
        len(values) == len(saved)
        and all(abs(x - y / UNIT) < 2e-9 for x, y in zip(values, saved, strict=True)),
        "terminal reading",
    )


def order(depths):
    ready = [0] * (len(depths) + 1)
    groups = []
    for k in sorted(range(len(depths)), key=depths.__getitem__):
        j = max(ready[k : k + 2])
        if j == len(groups):
            groups.append([])
        groups[j].append(k)
        ready[k : k + 2] = [j + 1] * 2
    return groups


def register(data, ruler, ref):
    require(
        data["manifest"] == ruler["manifest"] == PIN and data["join_pin"] == JOIN,
        "registration",
    )
    links = {}
    require([r["key"] for r in data["records"]] == ref["holders"] == HOMES, "holders")
    for j, row in enumerate(data["records"]):
        key, c, b, lags, bits = unpack("<IHHBH", bytes.fromhex(row["report"]))
        z = [lags // 3**k % 3 - 1 for k in range(5)]
        ticks = [c, c - z[0], c - z[1], c - z[2], b, b - z[3], b - z[4]]
        raw = bytes.fromhex(row["row24"])
        require(
            (key, bits & 3, ticks) == (HOMES[j], raw[0], ruler["counts"][j]), "journal"
        )
        # This panel has A2 leading and the other two near receivers trailing.
        require(z == [-1, -1, 1, 1, -1] and c == 4038 + abs(j - 4), "delivery pattern")
        require(
            [c + b - 3728, c + b - 3728, c + b - 3730] == ruler["receipt_positions"][j],
            "projection",
        )
        for nbr, d in zip(row["neighbors"], unpack_from("<3H", raw, 8), strict=True):
            if nbr in HOMES and d:
                links[j, HOMES.index(nbr)] = d
    require(all(links[j, i] == d for (i, j), d in links.items()), "opposed contacts")
    require(
        {k for k in links if k[0] < k[1]} == set(pairwise(range(10))) | {(1, 6)}
        and links[1, 6] == 34,
        "parked chord",
    )
    depths = [links[i, i + 1] for i in range(9)]
    require(depths == ref["priorities"] == ruler["priorities"], "priorities")
    require(
        order(depths) == ref["layers"] and order(depths[:-1]) == ref["active"], "visits"
    )
    return depths


def coefficients(x, y):
    """Stay and transfer from order x with exchanged electric price y."""
    m = (x + y) / 2
    d = x - m
    w = hypot(G, d)
    common = exp(-1j * (G + m))
    return common * (cos(w) - 1j * d * sin(w) / w), common * 1j * G * sin(w) / w


def pilot(sites, groups, record):
    """A lone lower moves against positive singles. Project on arrival, keep joint weight."""
    n = len(sites)
    require(
        groups == record["contacts"] and len(record["trials"]) == 2, "pilot schedule"
    )
    gaps = []
    for trial, s in zip(record["trials"], (0, n - 1), strict=True):
        first = next(
            i
            for i, group in enumerate(groups, 1)
            if any(s in (k, k + 1) for k in group)
        )
        require(
            (sites, sites[s], first, len(groups))
            == (trial["sites"], trial["sender"], trial["first"], trial["period"]),
            "sender",
        )
        energy = [16 * abs(j - s) / 108 for j in range(n)]

        def step(x, t, energy=energy):
            y = [exp(-1j * e) * z for e, z in zip(energy, x, strict=True)]
            for k in groups[t % len(groups)]:
                a, b = coefficients(*energy[k : k + 2])
                c, _ = coefficients(*energy[k : k + 2][::-1])
                y[k], y[k + 1] = a * x[k] + b * x[k + 1], b * x[k] + c * x[k + 1]
            return y

        ticks = [[complex(j == s) for j in range(n)]]
        for t in range(first + len(groups) * (n - 1)):
            ticks.append(step(ticks[-1], t))
        require(
            [v["mirror"] for v in trial["results"]]
            == [j for j in sites if j != sites[s]],
            "mirrors",
        )
        for hit in trial["results"]:
            j = sites.index(hit["mirror"])
            mark = next(t for t, x in enumerate(ticks) if abs(x[j]) ** 2 > 1e-10)
            yes = [ticks[mark][k] if k == j else 0j for k in range(n)]
            for t in range(mark, len(ticks)):
                u = ticks[t][s]
                p = abs(yes[s]) ** 2
                change = p + abs(u - yes[s]) ** 2 - abs(u) ** 2
                if p > 1e-10 or abs(change) > 1e-10:
                    break
                yes = step(yes, t)
            require(
                mark == hit["mark"]
                and t
                == hit["joint_first"]
                == hit["response_first"]
                == first + len(groups) * abs(j - s)
                and hit["visits"] == abs(j - s),
                "reply time",
            )
            require(
                abs(change - hit["contrast_at_joint"]) < 1e-12
                and abs(p - hit["joint_probability"]) < p * 1e-10,
                "reply rate",
            )
            gaps.append(abs(change))
    return min(gaps)


def colour():
    """Independent integer representation of all adjacent rank swaps."""
    words = sorted(set(permutations([1, 1, 2, 2, 3, 3])))

    def sign(a):
        return (
            0 if len(set(a)) < 3 else (-1) ** sum(x > y for x, y in combinations(a, 2))
        )

    def det(w, indices):
        return sign([w[i] for i in indices]) * sign(
            [w[i] for i in range(6) if i not in indices]
        )

    pairs = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4)]
    frame = [[det(w, (0, i, j)) for i, j in pairs] for w in words]

    def solve(target):
        # Unimodular sample with independent rows.
        a = [frame[i] + target[i] for i in (0, 1, 6, 7, 12)]
        for j in range(5):
            k = next(k for k in range(j, 5) if abs(a[k][j]) == 1)
            a[j], a[k] = a[k], a[j]
            a[j] = [v * a[j][j] for v in a[j]]
            for k in range(5):
                if k != j:
                    a[k] = [v - a[k][j] * u for u, v in zip(a[j], a[k], strict=True)]
        swaps = [x[5:] for x in a]
        require(
            [multiply(swaps, r, transpose=True) for r in frame] == target,
            "colour action",
        )
        return swaps

    return [
        [sum(u * v for u, v in zip(x, y, strict=True)) / 36 for x in zip(*frame)]
        for y in zip(*frame)
    ], [
        solve(
            [frame[words.index(w[:k] + w[k : k + 2][::-1] + w[k + 2 :])] for w in words]
        )
        for k in range(5)
    ]


def multiply(matrix, v, transpose=False):
    return [
        sum(a * b for a, b in zip(row, v, strict=True))
        for row in (zip(*matrix) if transpose else matrix)
    ]


GRAM, SWAPS = colour()


def inner(x, y):
    return sum(u.conjugate() * v for u, v in zip(x, multiply(GRAM, y), strict=True))


def layouts(group):
    """Six +1 charges and three weak ranks. Charge units are thirds."""
    minority = 0 if group == "N" else -3
    all_words = [
        tuple(
            minority if j == i else -3 - minority if j in weak else 1 for j in range(9)
        )
        + (minority,)
        for weak in combinations(range(9), 3)
        for i in weak
    ]
    return sorted(all_words, key=lambda w: tuple({1: 1, 0: 4, -3: 5}[q] for q in w))


def step(state, active, cuts, meter=True):
    """Advance all charge orders. Each of the five coefficients multiplies a signed triple pair."""
    out = {}
    price = 0.0
    for w, v in state.items():
        idle = sum(e * e for i, e in enumerate(cuts[w][:-1]) if i not in active) / 108
        out[w] = [exp(-1j * idle) * a for a in v]
        if meter:
            price += inner(v, v).real * sum(e * e for e in cuts[w]) / 108
    for k in active:
        moved = {}
        for w, x in out.items():
            z = w[:k] + w[k : k + 2][::-1] + w[k + 2 :]
            rotate = SWAPS[w[:k].count(1)] if w[k] == w[k + 1] == 1 else None
            other = multiply(rotate, x) if rotate else out[z]
            a, b = coefficients(cuts[w][k] ** 2 / 108, cuts[z][k] ** 2 / 108)
            moved[w] = [a * u + b * v for u, v in zip(x, other, strict=True)]
            # The price is on the input to the whole matching.
            if meter:
                original = multiply(rotate, state[w]) if rotate else state[z]
                price += (
                    G * (inner(state[w], state[w]) - inner(state[w], original)).real
                )
        out = moved
    return out, price


def forecast(hist):
    """Prediction using only the ordinary count-two rates."""
    result = {}
    for (f, a, b), r in hist.items():
        p = abs(coefficients((f + a) ** 2 / 108, (f + b) ** 2 / 108)[1]) ** 2
        result[f, a, b] = (
            r + p * (hist[f, b, a] - r) if (f + a < 0) != (f + b < 0) else r
        )
    return result


def vacancy(name, rec):
    m = 2 if name == "N" else 3
    slots = [5, 6, 8][:m]
    # Left vacancy beside +1. A fair primary contact writes +1 on one placement.
    answers = [Fraction(int(k == 6), 2) for k in slots]
    require(
        slots == rec["slots"]
        and list(map(str, answers)) == rec["first_cut_up"]
        and Fraction(rec["equal_mix_up"]) == sum(answers) / m
        and Fraction(rec["symmetric_weight"]) == 1 / Fraction(m),
        "vacancy control",
    )


def release(name, launch, groups, saved, ref):
    vacancy(name, saved["vacancy"])
    words = layouts(name)
    x = {
        w: [complex(a, b) / launch["unit"] for a, b in row]
        for w, row in zip(words, launch[name], strict=True)
    }
    cuts = {w: list(accumulate(w)) for w in words}
    require(all(v[-1] == 0 for v in cuts.values()) and len(x) == 252, "balance")
    require(
        all(sum(w[k] for w in words) == 84 * (name == "P") for k in range(9)),
        "uniform control",
    )

    def mark(edge, neg):
        return {w: v if (cuts[w][edge] < 0) == neg else [0j] * 5 for w, v in x.items()}

    runs = [x] + [mark(k, neg) for k in (3, 4) for neg in (True, False)]
    price = 0.0
    for t in range(5):
        rows = [{w: inner(v, v).real for w, v in state.items()} for state in runs]
        means = [sum(w[4] * p / 3 for w, p in row.items()) for row in rows]
        check([means[0], sum(means[1:3]), sum(means[3:])], saved["centre_t0_to_4"][t])
        rates = rows[0]
        require(abs(sum(rates.values()) - 1) < 1e-11, "normalization")
        for j, k in ((1, 3), (3, 2)):
            if t <= k:
                require(
                    max(abs(rows[j][w] + rows[j + 1][w] - p) for w, p in rates.items())
                    < 1e-12,
                    "early mark",
                )
        flux = [0.0] + [
            sum(p * cuts[w][k] for w, p in rates.items()) for k in range(10)
        ]
        q = [(b - a) / 3 for a, b in pairwise(flux)]
        require(
            all(
                abs(q[k] - sum(p * w[k] / 3 for w, p in rates.items())) < 1e-12
                for k in range(10)
            ),
            "flux reference",
        )
        shells = [sum(q[j] for j in range(9) if abs(j - 4) == k) for k in range(5)]
        check(q, saved["profile"])
        check(shells, saved["shell"])
        if t in (2, 3):

            def histogram(row):
                h = {}
                for w, p in row.items():
                    key = cuts[w][3], w[4], w[5]
                    h[key] = h.get(key, 0) + p
                return h

            bins = histogram(rates)
            if t == 2:
                before = bins
                predicted = forecast(before)
            else:
                marked = histogram({w: rows[3][w] + rows[4][w] for w in rates})
                require(
                    sorted(marked) == [tuple(row[:3]) for row in saved["bins"]]
                    and len(bins) == 26,
                    "bin coverage",
                )
                for f, a, b, *answers in saved["bins"]:
                    key = f, a, b
                    check([before[key], bins[key], marked[key]], answers)
                    require(abs(predicted[key] - marked[key]) < 1e-11, "held forecast")
        if t < 4:
            steps = [
                step(state, groups[t], cuts, i == 0) for i, state in enumerate(runs)
            ]
            runs = [y for y, _ in steps]
            price += steps[0][1]
    z = sum(inner(x[w], runs[0][w]) for w in words)
    error = max(
        abs(a * z - b) for w in words for a, b in zip(x[w], runs[0][w], strict=True)
    )
    require(error < 1e-11, "repetition")
    check([price, -phase(z)], saved["duration_and_phase"])
    check([price, -phase(z)], [ref["duration"][0], ref["phase"]])
    q3 = sum(a * p / 3 for (_, a, _), p in predicted.items())
    return {
        "shells": [round(x, 8) for x in shells],
        "centre_right_count3": round(q3, 8),
        "price": round(price, 8),
        "angle": round(-phase(z), 8),
    }


def radii(ruler, saved):
    """Each receiver supplies its own prediction before comparison with the two pilots."""
    lags = []
    for trial in ruler["nine"]["trials"]:
        lags.append(
            {trial["sender"]: 0, **{r["mirror"]: r["visits"] for r in trial["results"]}}
        )
    measured = [abs(lags[0][h] - lags[1][h]) / 2 for h in HOMES[:-1]]
    for ticks in zip(*ruler["counts"][:9], strict=True):
        predicted = [t - min(ticks) for t in ticks]
        require(predicted == measured, "range disagreement")
        for k in "NP":
            q = saved[k]["profile"][:9]
            shell = [
                sum(x for x, r in zip(q, predicted, strict=True) if r == j) / UNIT
                for j in range(5)
            ]
            check(shell, saved[k]["shell"])
    return list(map(int, measured))


def replay():
    require(read("manifest", PIN)["law"] == "reciprocal_seam_v5", "law")
    saved = read(
        "profile", "db6f570eef78755e5af1f21ea1bba7e3735eedda3e007df4e1106463112d22a2"
    )
    require(saved["unit"] == UNIT and saved["manifest"] == PIN, "scale")
    ruler = read(
        "ruler", "efeb299d50bb145ffe2175e0ed55fba7af112866ab13c09ef4a9082a5564a0b1"
    )
    ref = read("nine_meter", saved["source_sha256"])
    launch = read(
        "launches", "8d1c474efec8864fa31db0937dfe8b67c076e35c8a5a120863757995f2f75b6b"
    )
    depths = register(read("guide", saved["guide_sha256"]), ruler, ref)
    gaps = [
        pilot(sites, order(d), ruler[arm])
        for arm, sites, d in (
            ("ten", HOMES, depths),
            ("nine", HOMES[:-1], depths[:-1]),
            ("shortcut", [HOMES[i] for i in (1, 6)], [34]),
        )
    ]
    require(gaps[0] > 0.000647 and gaps[1] > 0.00147, "pilot strength")
    arms = {k: release(k, launch, ref["active"], saved[k], ref[k]) for k in "NP"}
    diff = [
        (a - b) / UNIT
        for a, b in zip(
            saved["N"]["duration_and_phase"],
            saved["P"]["duration_and_phase"],
            strict=True,
        )
    ]
    require(diff[0] > 0 > diff[1] > -1 / 3, "opposed comparisons")
    return {
        "receiver": HOMES[4],
        "seven_receiver_radii": radii(ruler, saved),
        "arms": arms,
        "minimum_pilot_changes": [round(g, 9) for g in gaps],
        "price_minus": diff[0],
        "angle_minus": diff[1],
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
