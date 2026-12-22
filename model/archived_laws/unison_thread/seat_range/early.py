"""A directional test using the next 295 receipt in the rim survey."""

from collections import Counter
from fractions import Fraction as F
import json
from math import comb
import numpy as np

from . import read as timing
from ..seat_rim import read as rim

check = timing.check
OUTSIDE = timing.SEATS
REMOTE = set(rim.FIRST + rim.PAYLOAD)
PILOT = (9 / 36, 2 / 27, 2 / 26, 0)


def cone(load, partners):
    """Overestimate all possible local predecessors of 294–295 on write 6."""

    def phases(h, j):
        return (0,) if load[h] == load[j] else (-1, 1)

    agenda = [(294, 295, u) for u in phases(294, 295)]
    seen = set()
    while agenda:
        a, b, u = agenda.pop()
        if (a, b, u) in seen:
            continue
        seen.add((a, b, u))
        for h, p in ((a, b), (b, a)):
            for k, j in enumerate(partners[h]):
                if j == p:
                    continue
                # Check the potential comparison before reading its score class.
                check(j not in REMOTE, "possible remote predecessor")
                for v in phases(h, j):
                    if v < u or (u == v == 0 and k > partners[h].index(p)):
                        continue
                    agenda.append((min(h, j), max(h, j), v))
    return seen


def trial(words, partners):
    """Only 295 sees the gate and the return. No charge identity test here."""
    check(words.shape == (2, 3) and partners[0, 0] == 294, "gate")
    return bool(words[0, 0] == 68 and ((words[1] == 52) & (partners[1] == 294)).any())


def audit():
    prior = timing.e.r.prior.read(timing.e.r.KEY)[0]["partners"]
    cones = {}
    skeleton = {}
    for key, setting, a in rim.packets():
        lab = np.take_along_axis(
            a["neighbors"][None, :, :],
            np.argsort(rim.r.PERM[a["slots"][:6]], axis=2),
            axis=2,
        )
        word = a["word"][:6]
        marked = trial(word[4:6, 295], lab[4:6, 295])
        # Diagnostic after seeing an excess larger than forecast. Read the
        # inputs of the actual contact and the opening direction separately.
        code = int(word[5, 295, lab[5, 295] == 294].item())
        eligible = bool(word[4, 295, 0] == 68 and code // 9 == 5)
        wins = int(a["lo"][1, 0] < a["hi"][1, 0])
        # All remaining data serve to audit the detector or its forecast.
        short = dict(word=word, lab=lab)
        seat = timing.e.SITES[timing.e.labels(short)[0]]
        if seat in OUTSIDE:
            check(word[4, 295, 0] == 68, "inside")
            check(marked == (eligible and wins), "wrong winner")
            timing.hypothesis(short, seat, prior)
            loads = word[4, :, 2] // 3 % 3
            nodes = cone(loads, prior)
            signature = (tuple(sorted(nodes)), tuple(np.delete(loads, list(REMOTE))))
            check(skeleton.setdefault(seat, signature) == signature, "different cone")
            if seat == 294:
                endpoints = {h for u, v, _ in nodes for h in (u, v)}
                check(all(loads[h] >= 1 for h in endpoints), "nearby vacancy")
                check(
                    {(u, v) for u, v, _ in nodes if {u, v} & {292, 293}}
                    == {(292, 295), (293, 295)},
                    "other entry",
                )
                check(all(loads[h] == 1 for h in (292, 293, 295)), "occupied receiver")
            cones[seat] = len(nodes)
        else:
            check(not marked and word[4, 295, 0] == 70, "gate failed")
        kind = None
        if marked:
            check(seat != 221, "fourth seat")
            kind = timing.relation(short, seat, 1)
        yield int(key), setting, seat, marked, cones, kind, eligible, wins


def conditional(strata):
    """Within each stratum condition on group sizes and total successes."""
    counts = Counter({0: 1})
    total = 1
    mean = F(0)
    for n, p, neg, pos in strata:
        if n + p == 0:
            continue
        k = neg + pos
        counts2 = Counter()
        for j in range(max(0, k - p), min(k, n) + 1):
            ways = comb(n, j) * comb(p, k - j)
            for i, value in counts.items():
                counts2[i + j] += value * ways
        total *= comb(n + p, k)
        mean += F(n * k, n + p)
        counts = counts2
    check(sum(counts.values()) == total, "normalization")
    marked = sum(a for _, _, a, b in strata)
    x = F(sum(n for i, n in counts.items() if i >= marked), total)
    return dict(
        minus=marked,
        plus=sum(b for _, _, a, b in strata),
        expected_minus=float(mean),
        upper_tail=float(x),
    )


def tail(pairs):
    result = conditional([(32, 32, n, p) for n, p in pairs])
    return dict(**result, passes=result["upper_tail"] <= 0.05)


def report():
    groups = Counter()
    marks = Counter()
    by_seat = Counter()
    hits = []
    cones = {}
    split = Counter()
    for i, (m, g, axis, sign, _), seat, mark, cones, kind, eligible, wins in audit():
        k = (m, g, axis, sign)
        groups[k] += 1
        marks[k] += int(mark)
        by_seat[seat] += 1
        if mark:
            hits.append([i, seat, kind])
        if m < 2 and axis < 2:
            h = seat if seat in OUTSIDE else 0
            for field, x in enumerate((1, eligible, mark, wins)):
                split[h, sign, field] += int(x)
    paired = [[], []]
    entries = []
    for m, g, axis, sign in sorted(groups):
        if sign == 1:
            continue
        config = rim.stat(m, g)
        q, d = config["q"], config["d"]

        def predict(s):
            return (
                32
                * q
                * sum(
                    (1 + d * s * rim.polarity(OUTSIDE, h, axis)) * p / 4
                    for h, p in zip(OUTSIDE, PILOT, strict=True)
                )
            )

        pair = [marks[m, g, axis, s] for s in (-1, 1)]
        check(all(groups[m, g, axis, s] == 32 for s in (-1, 1)), "incomplete stratum")
        if axis < 2:
            paired[m == 2].append(pair)
        entries.append(
            dict(
                width=m,
                volume_arm=g,
                axis=axis,
                d=d,
                q=q,
                predicted=[predict(s) for s in (-1, 1)],
                observed=pair,
            )
        )
    check(len(entries) == 15 and len(cones) == 4, "coverage")

    def within(first, second):
        return conditional(
            [
                tuple(split[h, s, f] for f in (first, second) for s in (-1, 1))
                for h in OUTSIDE
            ]
        )

    diagnostic = dict(
        columns=["trials", "eligible", "marked", "winning_direction"],
        minus_then_plus={
            h: [[split[h, s, f] for f in range(4)] for s in (-1, 1)]
            for h in (*OUTSIDE, 0)
        },
        eligible_within_seat=within(0, 1),
        marked_within_seat=within(0, 2),
        marked_within_eligible=within(1, 2),
        all_directions=conditional(
            [(256, 256, *[sum(split[h, s, 3] for h in (*OUTSIDE, 0)) for s in (-1, 1)])]
        ),
    )
    return dict(
        cone_sizes=cones,
        by_seat={h: [sum(s == h for i, s, _ in hits), by_seat[h]] for h in OUTSIDE},
        inside=sum(n for h, n in by_seat.items() if h not in OUTSIDE),
        identity=dict(Counter(kind for _, _, kind in hits)),
        lower=sum(4 * row["q"] * row["d"] for row in entries if row["axis"] == 0),
        prediction=sum(
            row["predicted"][0] - row["predicted"][1]
            for row in entries
            if row["axis"] < 2
        ),
        primary=tail(paired[0]),
        control=tail(paired[1]),
        posthoc=diagnostic,
        strata=entries,
        hits=hits,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
