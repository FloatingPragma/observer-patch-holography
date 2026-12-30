"""Test two source potentials on five observers with an unknown additive reference.

After division by the captured amount, source-independent offsets at each clock
cancel on subtracting the two exposures. The remaining model is
D(y) = C + A/r(p,y) - B/r(q,y), with independent nonnegative source strengths.
The intervals below give each length and each measured D its own error.
The five local counts use one receipt unit. The separate 768-grant calculation
divides each clock by its own number of receipts per grant in the ordinary arm.
The drive and shutter define the exposure. A claim about proper time would
additionally require an independent physical duration and propagation standard.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "read.py"))
LAB, counts = R["LAB"], R["counts"]


def inverse_length(square, error, *, interior=False):
    """Outer (or certified inner) interval for the allowed reciprocal root."""
    assert square > 0 and 0 <= error < 1
    grid = 10**9
    lower = isqrt(grid**2 * square.denominator // square.numerator)
    if interior:
        assert error > 0
        lo, hi = Q(lower + 1, grid) / (1 + error), Q(lower, grid) / (1 - error)
        assert lo < hi
        return lo, hi
    return Q(lower, grid) / (1 + error), Q(lower + 1, grid) / (1 - error)


def compatible(u, v, delta, error, minimum_strength=0):
    # Eliminate the unrestricted offset C by requiring every lower endpoint for
    # C to lie below every upper endpoint. These are linear constraints on A,B.
    planes = [
        (u[j][0] - u[i][1], v[i][0] - v[j][1], delta[j] - delta[i] + 2 * error)
        for i, j in product(delta, repeat=2)
    ]
    planes.extend([(-1, 0, -minimum_strength), (0, -1, -minimum_strength)])
    lower_b = [row for row in planes if row[1] < 0]
    upper_b = [row for row in planes if row[1] > 0]
    lines = [(a, c) for a, b, c in planes if b == 0]
    for a, b, c in lower_b:
        for d, e, f in upper_b:
            lines.append((a * e - b * d, c * e - b * f))

    # A lower bound exceeding an upper bound, or 0 <= c with c < 0,
    # rules out all magnitudes of both source strengths.
    lo, hi = Q(0), None
    for a, c in lines:
        if a == 0 and c < 0:
            return False
        if a < 0:
            lo = max(lo, Q(c) / a)
        if a > 0:
            hi = Q(c) / a if hi is None else min(hi, Q(c) / a)
    return hi is None or lo <= hi


def contrasts(cases, homes, relative):
    delta = dict.fromkeys(homes, Q(0))
    for sign, case in zip((1, -1), cases, strict=True):
        captured = len(case["triggers"])
        for y in homes:
            full, held, refund = (
                sum(counts(case[k], y)[3:]) for k in ("full", "held", "refund")
            )
            assert full - held == refund and full > 0
            gap = Q(refund, captured)
            if relative:
                # This comparison uses the original equal-length 768-grant
                # trains, and calibrates each clock against its own full arm.
                gap *= Q(768, full)
            delta[y] += sign * gap
    return delta


def check(level):
    row, chart, sites = LAB["panel"](level)
    p, q = sites[2:4]
    homes = [y for y in sites if y not in (p, q)]
    calibration = LAB["load"](HERE.parents[1] / "columns.json.gz")[str(level)]
    model = {
        y: R["certificate"](chart, row["sink"], y, calibration[str(y)]) for y in sites
    }

    def weight(a, b):
        u, s, _, _ = model[a]
        return Q(u[b], s)

    rulers = {
        "limit": {
            (a, y): (weight(a, a) + weight(y, y) - weight(a, y) - weight(y, a)) / 3
            for a in (p, q)
            for y in homes
        }
    }
    dose = 384
    shots = LAB["load"](HERE.parents[1] / "held.json.gz")[str(level)]["shots"]
    for prep in shots[f"{p}/{dose}"]:

        def issued(a, b):
            return sum(counts(shots[f"{a}/{dose}"][prep]["pages"], b)[:3])

        rulers[prep] = {
            (a, y): Q(
                issued(a, a) + issued(y, y) - issued(a, y) - issued(y, a), 3 * dose
            )
            for a in (p, q)
            for y in homes
        }
    assert len(rulers) == 9
    old = LAB["load"](HERE.parent / "profile.json.gz")[str(level)]
    held = LAB["load"](HERE / "books.json.gz")[str(level)]["cases"]
    emitters = {int(key.split("/")[0]) for key in old}
    assert len(emitters) == 1
    emitter = emitters.pop()
    equal_trains = [old[f"{emitter}/{a}"] for a in (p, q)]
    assert equal_trains[0]["full"] == equal_trains[1]["full"]
    trials = {
        "768 grants": contrasts(equal_trains, homes, False),
        "768 grants relative to ordinary local rates": contrasts(
            equal_trains, homes, True
        ),
    }
    for n in (128, 512):
        preps = [held[f"{a}/{n}"] for a in (p, q)]
        assert all(len(case["triggers"]) == n for case in preps)
        delta = contrasts(preps, homes, False)
        trials[f"{n} captures"] = delta
        clean = dict(delta)
        for sign, case in zip((1, -1), preps, strict=True):
            full, parked = (
                R["DOORS"](s, chart, row["sink"]) for s in case["directions"]
            )
            for y in homes:
                _, scale, rotations, _ = model[y]
                clean[y] -= sign * Q(R["remainder"](rotations, parked, full), scale * n)
        assert all(clean[y] == weight(y, p) - weight(y, q) for y in homes)
        trials["after measured door corrections"] = clean

    for key, delta in trials.items():
        accepts = set()
        error = Q(1, 100)
        if key == "128 captures" and level == 2:
            error = Q(3, 100)
        if key == "512 captures":
            error = Q(1, 200)
        wider = set()
        for name, squared in rulers.items():
            inv = {
                pair: inverse_length(value, Q(1, 1000))
                for pair, value in squared.items()
            }
            u = {y: inv[p, y] for y in homes}
            v = {y: inv[q, y] for y in homes}
            # A synthetic control in the interior of the admitted length bands.
            sham = {y: 7 + (3 * sum(u[y]) - 5 * sum(v[y])) / 2 for y in homes}
            assert compatible(u, v, sham, 0)
            if compatible(u, v, delta, error):
                accepts.add(name)
            if key == "512 captures" and compatible(u, v, delta, Q(1, 100)):
                wider.add(name)
            # A successful fit must also work for physically allowed lengths
            # inside the exact error bars and for strictly positive strengths.
            if name in accepts or name in wider:
                inner_u, inner_v = (
                    {
                        y: inverse_length(squared[s, y], Q(1, 1000), interior=True)
                        for y in homes
                    }
                    for s in (p, q)
                )
                allowance = error if name in accepts else Q(1, 100)
                assert compatible(inner_u, inner_v, delta, allowance, Q(1, 1000))
            if (level, key, name) == (1, "128 captures", "blank"):
                # A feasible fit to the actual five records at the nominal
                # radii. These coefficients are a control, not a prediction.
                c, a, b = Q(-21676, 100000), Q(349009, 100000), Q(342179, 100000)
                for y in homes:
                    lo, hi = inverse_length(squared[p, y], 0)
                    low, high = inverse_length(squared[q, y], 0)
                    assert delta[y] - Q(92, 10000) <= c + a * lo - b * high
                    assert c + a * hi - b * low <= delta[y] + Q(92, 10000)
        print(
            level,
            key,
            "clock contrasts",
            [round(float(delta[y]), 6) for y in homes],
            "reading error",
            float(error),
            "admitted rulers",
            sorted(accepts),
        )
        if level == 2:
            assert not accepts
        if level == 2 and key == "512 captures":
            assert wider == {"limit", "268/2"}
            print("512 captures at 0.01 reading error", sorted(wider))
        if level == 1 and key == "768 grants":
            assert {"blank", "direct"} <= accepts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        check(level)
