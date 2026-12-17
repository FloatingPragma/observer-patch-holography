"""Public terminal surprise, using bits and the reference probabilities."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import asin, log, sqrt
from pathlib import Path

from ..sky import sky
from ..skycontrol import one

HERE = Path(__file__).resolve().parent
INPUTS = (
    "sky/report.json",
    "sky/tangent.json",
    "sky/balls.json",
    "skycontrol/result.json",
)
R = F(3, 4)
ALPHA = 1e-6


def mean(xs, weights):
    return F(sum(x * n for x, n in zip(xs, weights, strict=True)), sum(weights))


def moments(xs, counts):
    m = mean(xs, counts)
    return m, mean([(x - m) ** 2 for x in xs], counts)


def surprise(sizes):
    # Reference outcomes are equiprobable on the retained completions.
    n = sum(sizes)
    out = [n.bit_length() - m.bit_length() for m in sizes]
    assert all(m > 0 and m << h == n for m, h in zip(sizes, out, strict=True))
    return out


def check_router(rows, sizes):
    assert list(map(sum, rows)) == [32] * 3
    assert [mean(col, [8, 7, 1]) * 2 for col in zip(*rows, strict=True)] == sizes
    x = surprise(sizes)
    b, a, c = [mean(x, row) for row in rows]
    assert a - b == R * R - 2 * R and c - b == R * R + 2 * R
    between = moments([b, a, c], [8, 7, 1])[1]
    assert between == F(585, 1024)
    return {
        "means": [str(b), str(a), str(c)],
        "between": str(between),
        "private_variance": str(moments(x, sizes)[1] - between),
    }


def narrow():
    # Width-three, power-of-two completion counts with total 64.
    # Blank contributes 32 integral mass units, A and C add 28 and 4.
    out = []
    for low in range(4):
        steps = [64 >> (low + i) for i in range(4)]
        for d0 in range(33):
            for d3 in range(33):
                d2 = d0 - 2 - 2 * d3
                d1 = 32 - d0 - d2 - d3
                mass = [28 + d0, d1, d2, 4 + d3]
                if min(d1, d2) < 0 or any(
                    m % k for m, k in zip(mass, steps, strict=True)
                ):
                    continue
                sizes = [
                    k for m, k in zip(mass, steps, strict=True) for _ in range(m // k)
                ]
                out.append(
                    {
                        "low": low,
                        "bins": len(sizes),
                        "mass": mass,
                        "variance": str(moments(surprise(sizes), sizes)[1]),
                    }
                )
    return out


def reading(sizes, counts, q):
    x = surprise(sizes)
    m, var = moments(x, sizes)
    _, emp = moments(x, counts)
    # Union bound over two moments for each of two registers.
    low = min(x)
    width = max(x) - low
    unit = [F(a - low, width) for a in x]
    eps = sqrt(log(8 / ALPHA) / (2 * sum(counts)))
    lb = width**2 * (
        float(mean([a * a for a in unit], counts))
        - eps
        - (float(mean(unit, counts)) + eps) ** 2
    )
    assert lb > 0.25
    return {
        "bins": len(x),
        "trials": sum(counts),
        "mean": str(m),
        "variance": str(var),
        "ratio": str(4 * var),
        "sample_variance": float(emp),
        "sample_ratio": float(emp) / (q * (1 - q)),
        "variance_lower": lb,
    }


def echo():
    # Recompute one-live conditional laws with the v5 pulses. Here q=0 or 1
    # conditions on the original branch before either outcome is available.
    flags, marked = zip(*(one.triple(w) for w in one.WORDS), strict=True)
    ans = []
    for settings in (flags, marked):
        empty = [
            round(float(one.joint("01", q, settings)[1].sum()), 12) for q in (0, 1)
        ]
        ans.append({"blank_given_BD_AC": empty, "contrast": 2 * (empty[1] - empty[0])})
    assert abs(ans[0]["contrast"] - float(R**2)) < 1e-12
    assert abs(ans[1]["contrast"]) < 1e-12
    return ans


def run():
    src = sky.registration()
    files = {name: (HERE.parent / name).read_bytes() for name in INPUTS}
    reports, tangent, balls, live = map(json.loads, files.values())
    assert (
        src["manifest"]
        == reports["manifest"]
        == tangent["manifest"]
        == balls["source"]
        == live["manifest"]
    )
    app = tangent["apparatus"]
    assert app["receiver"] == reports["receiver"] == 1600534550
    assert tangent["extract"] == src["extract"]
    ref = next(a for a in reports["records"] if a["word"] == "01")
    five = [4, 1, 1, 1, 1]
    assert (
        max(abs(p - m / 8) for p, m in zip(ref["receiver"], five, strict=True)) < 1e-12
    )
    record = tangent["records"][0]
    assert record["input"] == ["1/2", "0", "0", "3/4"]
    sizes = app["possibilities"]
    assert sizes == [len(c) for c in record["outside_completions"]]
    assert record["public"] == [sum(c) for c in record["outside_completions"]]
    assert (
        sum(record["public"]) == tangent["trials"]
        and sum(ref["counts"]) == reports["trials"]
    )
    nineteen = check_router(app["routing"], sizes)
    # Infer q from the clock and the separate unconditioned echo. Reserve
    # the incidence count of the other receiver experiment for comparison.
    clock = ref["clock"]
    nu = clock["ticks"] / (2 * clock["pairs"] + clock["missed"])
    hit = (
        next(a for a in balls["trials_by_radius"] if a["word"] == "01")["return_count"]
        / balls["trials"]
    )
    q = (hit + sqrt(hit**2 + 32 * nu**2)) / 2
    assert abs(q - ref["inferred_exterior"]) < 1e-12
    z = sqrt(1 - R**2)
    cap = float(R) / (1 + z)
    phi = float(R**2) - 1.5 * z * (asin(R) - R * z) / R
    assert 0 < phi < cap < R**2
    # Feasible alternative. Same first variation, different fluctuations.
    small = [8] * 5 + [4] * 3 + [2] * 3 + [1] * 6
    code = [
        [1] * 4 + [8] + [4] * 3 + [2] * 3 + [0] * 4 + [1] * 2,
        [8] * 4 + [0] * 13,
        [0] * 11 + [8] * 4 + [0] * 2,
    ]
    compact = check_router(code, small)
    return {
        "manifest": src["manifest"],
        "extract": src["extract"],
        "homes": list(src["homes"]),
        "receiver": app["receiver"],
        "sha256": {name: sha256(b).hexdigest() for name, b in files.items()},
        "clock_echo_q": q,
        "held_q": 1 - record["incoming"][0] / tangent["trials"],
        "simultaneous_failure_bound": ALPHA,
        "sharp_variance": "1/4",
        "readers": [
            reading(five, ref["counts"], q),
            reading(sizes, record["public"], q),
        ],
        "cap": cap,
        "max_variance": cap**2 / 4,
        "fixed_volume_slope": phi,
        "five_live_and_marked": echo(),
        "nineteen": nineteen,
        "width_three": narrow(),
        "seventeen_control": compact,
    }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
