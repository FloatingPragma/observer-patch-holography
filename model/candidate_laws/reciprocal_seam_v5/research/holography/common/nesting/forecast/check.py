"""Compare newly selected apertures with two-radius forecasts."""

import json
from collections import Counter
from hashlib import sha256
from itertools import combinations, pairwise

from flint import arb, ctx

from .. import compare, shells
from ..propagation import balls
from . import issue

HERE = issue.HERE
PIN = "43803f94ed5cc15d3973d99d4d28357d419f7db426cc0721ea7f757517a6e417"


def gap(x, y, bvec, l, m, n):
    u = x[n] - x[m]
    v = x[m] - x[l]
    return ((u + v) * y[m] - u * y[l] - v * y[n]) / (
        (u + v) * bvec[m] + u * bvec[l] + v * bvec[n]
    )


def read():
    bundle = (HERE / "issued.json").read_bytes()
    assert sha256(bundle).hexdigest() == PIN
    forecasts = json.loads(bundle)
    source = json.loads((HERE.parent / "propagation/records.json").read_text())
    reg, words, primary, digests = compare.sharp.replay()
    pairs, _, _ = compare.sharp.holding(words, primary)
    reg = balls.response.tree(reg)
    mask = balls.selectors(reg["sites"])
    for side, columns in mask.items():
        for cut in forecasts["extra"]:
            columns.append(
                [k for k, s in enumerate(reg["sites"]) if (s in cut) == (side == "in")]
            )
    result = []
    tally = {"in": Counter(), "out": Counter()}
    with ctx.workprec(192):
        rr = [balls.ball(t) for t in issue.RADII]
        x = [arb(0)] + [z * z for z in rr]
        for item, claim in zip(source["passing"], forecasts["forecasts"], strict=True):
            case = item["case"]
            assert case == claim["case"]
            h, j, side, stop, i, k, d = case
            assert (i, k, d) in pairs
            plan = balls.response.topology(reg, h)
            a, b = [list(balls.positions(plan, j, words[g]))[stop - 1] for g in (i, k)]
            s = balls.entropy(arb(d - 1) / (2 * d - 1), a, b, mask)[side]
            assert all(
                abs(z - u) < 1e-11 for z, u in zip(s[:4], item["s"], strict=True)
            )
            # Recover the two moments independently of the issue-time code.
            slope = (rr[3] * s[3] - rr[2] * s[2]) / (x[4] - x[3])
            offset = rr[2] * s[2] - slope * x[3]
            pred = [(slope * r * r + offset) / r for r in rr[4:]]
            assert all(
                abs(z - u) < 1e-9 for z, u in zip(pred, claim["expected"], strict=True)
            )
            y = [arb(0)] + [r * z for r, z in zip(rr, s, strict=True)]
            sec = [
                (v - u) / (b - a)
                for (a, b), (u, v) in zip(pairwise(x), pairwise(y), strict=True)
            ]
            up = [b - a for a, b in pairwise(sec)]
            strict = all(z > 0 for z in up)
            assert strict or any(z < 0 for z in up)
            assert all(z > 0 for z in up[:3])
            assert all(abs(z - p) > 1e-10 for z, p in zip(s[4:], pred, strict=True))
            ss = list(map(float, s))
            budget, _, _ = shells.fit(list(map(float, rr)), ss)
            assert all(abs(z - u) < 1e-14 for z, u in zip(s, ss, strict=True))
            # At least one chord obstruction above the claimed common bound.
            bvec = [arb(0), *rr]

            assert any(
                gap(x, y, bvec, *idx) > arb("0.01416196")
                for idx in combinations(range(7), 3)
            )
            assert s[5] < pred[1] - arb("0.00900448")
            assert abs(s[4] - pred[0]) > arb("0.00338102")
            if min(item["segment_weights"]) > 0:
                assert s[4] < s[3] or s[5] < s[4]
            t = tally[side]
            t["total"] += 1
            t["above5" if s[4] > pred[0] else "below5"] += 1
            t["above6" if s[5] > pred[1] else "below6"] += 1
            t["positive6"] += int(strict)
            t["segment4"] += int(min(item["segment_weights"]) > 0)
            t["segment4_positive6"] += int(strict and min(item["segment_weights"]) > 0)
            result.append(
                {
                    "case": case,
                    "s": ss,
                    "extra_slope_jumps": list(map(float, up[-2:])),
                    "positive6": strict,
                    "min_uniform_error": budget,
                }
            )
    return {
        "manifest": digests["manifest.json"],
        "pin": PIN,
        "summary": tally,
        "readings": result,
    }


if __name__ == "__main__":
    run = read()
    (HERE / "measured.json").write_text(json.dumps(run, indent=2) + "\n")
    print(run["summary"])
    print([z for z in run["readings"] if 340 in z["case"]])
    print([z["case"] for z in run["readings"] if z["positive6"]][:10])
