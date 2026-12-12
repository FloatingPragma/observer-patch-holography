"""One local Maxwell calibration, two coupling maps and a separating normal echo."""

from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt, floor, ceil
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
TURN = HERE.parent / "action_area/turn/record.json"
ROOTS = HERE.parents[5] / "code/P_derivation/runtime/selection_accounting.json"
TURN_HASH = "c150794ea9ea4c820af1dc56e39b63e0bbbbe3d62e61664644669b2a21f4871b"
MAP_HASH = "9d8033e0f6bc6bcdfe1312589db70caa3a9768ecbe0993ffd21549c17aec6031"


def pinned(path, digest):
    b = path.read_bytes()
    assert sha256(b).hexdigest() == digest
    return json.loads(b)


def prices(data):
    def price(row):
        return -sum(map(Q, row["phases"]))

    legs = {tuple(sorted(t["path"])): price(t) for t in data["direct"]}
    assert len(legs) == 19 and len(data["turns"]) == 30
    for t in data["turns"]:
        i, j, k = t["path"]
        assert price(t) == legs[tuple(sorted((i, j)))] + legs[tuple(sorted((j, k)))]
    (D,) = set(legs.values())
    M = []
    for r in data["paired_magnetic"].values():
        M.append(abs(Q(r["mean_change"])) / (2 * abs(Q(r["phase"]))))
    assert M == [6, 6] and D == Q(1, 54)
    return D, M[0]


def atan(x):
    # Alternating series, even number of terms.
    s = sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(20))
    return s, s + x**41 / 41


def circle():
    a, b = atan(Q(1, 5))
    c, d = atan(Q(1, 239))
    return 16 * a - 4 * d, 16 * b - 4 * c


def root(x, upper=False):
    den = 10**30
    y = isqrt(x.numerator * den**2 // x.denominator)
    return Q(y + int(upper), den)


def enclose(values):
    scale = 10**14
    return [floor(scale * values[0]), ceil(scale * values[1])]


def predictions(row, D, M):
    assert row["support"] == "interval_certified_fixed_point"
    pi = circle()
    a = row["alpha_inv_enclosure"]
    alpha = [1 / Q(a["hi"]), 1 / Q(a["lo"])]
    upper = (False, True)
    u = [D * root(Q(3), i) for i in upper]
    H = [1 / (2 * M * u[1 - i]) for i in upper]
    P = [(1 + root(Q(5), i)) / 2 + root(pi[i], i) * alpha[i] for i in upper]
    echo = [8 * pi[i] * alpha[i] / (9 * u[1 - i]) for i in upper]
    tick = [root(P[i] / H[1 - i], i) for i in upper]
    return dict(
        map=row["id"],
        grain=enclose(P),
        round_trip=enclose(echo),
        planar_tick=enclose(tick),
    )


def counts(window, n):
    a, b = window
    assert (n * a) // 10**14 == (n * b) // 10**14 and n * a % 10**14
    return [(n * a) // 10**14, (n * a) // 10**14 + 1]


def separate(fast, slow):
    for n in range(1, 10001):
        a, b = counts(fast, n), counts(slow, n)
        if a[1] < b[0]:
            return dict(trips=n, shorter=a, longer=b)
    raise ValueError("insufficient timing range")


def record():
    data = pinned(TURN, TURN_HASH)
    D, M = prices(data)
    maps = pinned(ROOTS, MAP_HASH)
    rows = [predictions(row, D, M) for row in maps["historical_outputs"][:2]]
    return dict(
        release=data["release"],
        manifests=data["manifests"],
        turn_sha256=TURN_HASH,
        map_sha256=MAP_HASH,
        centres=data["centres"],
        electric=str(D),
        magnetic=str(M),
        u_squared=str(3 * D**2),
        area_squared_per_fourth_power_of_light_step=str(1 / (12 * M**2 * D**2)),
        scale=10**14,
        hypotheses=rows,
        clock=separate(rows[1]["round_trip"], rows[0]["round_trip"]),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
