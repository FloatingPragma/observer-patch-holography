"""Use only the unmodified birth. Sum both nonblank outcomes in every class."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import isqrt
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
RAW = HERE / "readings.json"
OUT = HERE / "ordinary.json"
SCALE = 10**10
ERROR = Q(3, 10000)


def need(test):
    if not test:
        raise ValueError("ordinary comparison outside the certified domain")


def length(point):
    return isqrt(sum(t * t for t in point) * SCALE**2)


def summary(x, y, N):
    # Lower and upper estimates use integer square roots at a common scale.
    # A partition into three messages only merges one pair.
    v = list(zip(x, y, strict=True))
    need(len(v) == 4)
    magnitudes = [length(t) for t in v]
    S4 = (1 + Q(sum(magnitudes), N * SCALE)) / 2
    three = max(
        length((x[i] + x[j], y[i] + y[j]))
        + sum(magnitudes[k] for k in range(4) if k not in (i, j))
        for i in range(4)
        for j in range(i)
    )
    S3 = (1 + Q(three + 3, N * SCALE)) / 2
    axis = max(
        length(tuple(sum(s * t for s, t in zip(signs, a)) for a in (x, y)))
        for signs in product((-1, 1), repeat=4)
    )
    blind = (1 + Q(axis + 1, N * SCALE)) / 2
    return S4, S3, blind


def contrast(table, N):
    need(len(table) == 4)
    need(all(len(r) == 3 and all(type(a) is int and a >= 0 for a in r) for r in table))
    need(sum(map(sum, table)) == N)
    return [a - b - c for a, b, c in table]


def single(x, moments):
    lo = Q(99142, 100000)
    t = Q(5468, 100000)
    h = Q(9, 100)
    G = Q(614, 1000)
    r, k = map(Q, moments[0][:2])
    need(1 >= x >= lo and 7 * r / 60 + k / 20 >= t)
    need(lo * (1 + t) > 1 and Q(11, 24) * h * h + lo * t * h > 1 - lo)
    for entry in moments:
        r, k = map(Q, entry[:2])
        need(0 < 7 * r / 2 - k / 4 < G)
    return 1 - G * h


def down(q):
    return (q * 10**8).__floor__() / 10**8


def report(data):
    N = data["trials_per_setting"]
    need(N == 2**33 and data["tags"][0] == "1" and data["settings"] == ["1", "i"])
    need(data["outcomes"] == ["blank", "word 0", "word 1"])
    need([a["owners"] for a in data["results"]] == [[1, 3], [10, 11], [25, 66]])
    first = data["results"][0]["banks"][1]
    need(first["wait"] == 1)
    raw = first["observed"]["release"]["counts"][0][0]
    x = Q(sum(contrast(raw, N)), N)
    measured = x - Q(2, 10000)
    moments = [a["moments"] for a in data["results"]]
    floor = single(measured, moments)
    arms = []
    for arm in data["results"]:
        rows = []
        for bank in arm["banks"]:
            need(len(bank["observed"]["release"]["counts"][0]) == 2)
            a, b = (contrast(c, N) for c in bank["observed"]["release"]["counts"][0])
            S4, S3, axis = summary(a, [-v for v in b], N)
            need(S4 - ERROR > Q(972, 1000) and S4 <= 1 + ERROR)
            rows.append(
                dict(
                    wait=bank["wait"],
                    four_lower=down(S4 - ERROR),
                    three_upper=min(1, -down(-S3 - ERROR)),
                    one_axis_ceiling=min(1, -down(-axis - ERROR)),
                )
            )
        need(len(rows) == 10 and min(t["three_upper"] for t in rows) < 0.94)
        need(min(t["one_axis_ceiling"] for t in rows) < 0.85)
        arms.append(dict(owners=arm["owners"], banks=rows))
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        source_sha256=sha256(RAW.read_bytes()).hexdigest(),
        level=1,
        scope="Ordinary simulated birth only. Exact sharp-word retention and trusted signed effects. Bounds concern one decoded qubit and classical reports.",
        calibration=dict(
            owners=[1, 3],
            wait=1,
            setting="1",
            trials=N,
            blanks=sum(r[0] for r in raw),
            contrast=str(x),
            contrast_lower=down(measured),
            theta_upper="9/100",
            every_wait_lower=str(floor),
        ),
        joint_error=str(ERROR),
        arms=arms,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    d = report(json.loads(RAW.read_bytes()))
    raw = json.dumps(d, indent=2, ensure_ascii=False) + "\n"
    if args.write:
        with OUT.open("x") as f:
            f.write(raw)
    else:
        need(OUT.read_text() == raw)
    print(d["calibration"])
    for r in d["arms"]:
        print(
            r["owners"],
            [
                min((x[k], x["wait"]) for x in r["banks"])
                for k in ("four_lower", "three_upper", "one_axis_ceiling")
            ],
        )
