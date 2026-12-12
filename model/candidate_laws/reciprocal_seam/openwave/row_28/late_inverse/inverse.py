"""Recover the three-site wave comparison from two late tap records."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix
import sympy as sp

from ..central_capacity import measure as native

HERE = Path(__file__).resolve().parent
LDC = HERE.parents[6] / "large-defect-collider"
PRIOR = HERE.parent / "central_capacity/readings.json"
OUT = HERE / "late.json"
Q = sp.Rational
RIGHT, LEFT = native.TAPS
MIDDLE = native.CENTRE, native.BEACON
TAPS = (RIGHT, MIDDLE, LEFT)
SIGNS = (-1, 1, 1)
WAIT, COUNT = 61, 30


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def collect(ldc, archive):
    """Original booked charges, exact signed seam updates and Collider replay."""
    prior = json.loads(PRIOR.read_bytes())
    sample = json.loads(native.RAW.read_bytes())
    check(
        digest(native.RAW) == prior["material_sha256"]
        and prior["manifests_sha256"] == sample["manifests_sha256"],
        "Cut mismatch",
    )
    if archive:
        check(
            json.loads(json.dumps(native.marked.clock.m.aperture(archive))) == sample,
            "Archive",
        )
    graph, seams, rings, rim, C, G, rejected = native.survey(sample)
    check(rejected == 14 and [list(r) for r in rings] == prior["faces"], "Survey")
    stocks, reference = native.calibration(graph, seams, rings, rim, C, G)
    arms = [
        native.write(graph, seams, rings, reference, stocks, w) for w in native.WORDS
    ]
    sys.path.insert(0, str(ldc / "science/sphere_light"))
    import light

    check(all(len(r) == 6 for r in rings), "Area")
    chart = SimpleNamespace(
        C=csr_matrix(np.array(C.tolist(), float)), area=lambda rule: np.ones(3)
    )
    step = light.Stepper(chart)
    E = np.array([[float(a.read(*e)) for a in arms] for e in rim])
    B = np.zeros((3, len(arms)))
    logs = {w: [[], [], []] for w in native.WORDS}
    for t in range(WAIT + COUNT):
        before = E.copy()
        step.step(E, B)
        for j, (w, a) in enumerate(zip(native.WORDS, arms, strict=True)):
            raw = [a.read(*e) for e in TAPS]
            a.step()
            if t < WAIT:
                continue
            for i, ((u, v), sign) in enumerate(zip(TAPS, SIGNS, strict=True)):
                val = a.read(u, v)
                check(val == -a.read(v, u), "Facing inconsistency")
                diff = val - raw[i]
                k = rim.index(native.edge(u, v))
                check(
                    abs((E[k, j] - before[k, j]) * (1 if u < v else -1) - float(diff))
                    < 1e-12,
                    "Collider comparison",
                )
                logs[w][i].append(Q(sign * diff))
    return logs, prior


def delta(y):
    return [2 * b - a - c for a, b, c in zip(y, y[1:], y[2:])]


def fit(right, left):
    """Only nine right and three left samples enter. No absolute launch time."""
    check(len(right) == 9 and len(left) == 3, "Training window")
    d1 = delta(right)
    d2 = delta(d1)
    d3 = delta(d2)
    M = sp.Matrix.hstack(*map(sp.Matrix, (right[3:6], d1[2:5], d2[1:4])))
    if M.det() == 0:
        return {"rank": M.rank()}
    inv = M.inv()
    p = -inv * sp.Matrix(d3)
    q = inv * sp.Matrix(left)
    return {
        "rank": 3,
        "p": list(p),
        "q": list(q),
        "inverse_norm": max(sum(abs(z) for z in inv.row(i)) for i in range(3)),
    }


def divide(p, q):
    """Polynomial division of the endpoint transfer into the monic cubic."""
    p0, p1, p2 = p
    t0, t1 = q[0] / q[2], q[1] / q[2]
    a3 = t1 - p2
    b2 = t0 - p1 - a3 * t1
    a1 = (p0 + a3 * t0) / b2
    a2 = -t1 - a1
    b1 = a1 * a2 - t0
    return [a1, a2, a3, b1, b2]


def model(p, q):
    a, b, c, d, e = divide(p, q)
    check(d > 0 and e > 0, "Non-positive coupling")
    u, v = sp.sqrt(d), sp.sqrt(e)
    J = sp.Matrix([[a, -u, 0], [-u, b, -v], [0, -v, c]])
    return J, q[2] * u * v


def forecast(J, first, n):
    """Six private samples reconstruct the two consecutive three-vector records."""
    check(len(first) == 6, "Cauchy window")
    a, b, u, v = J[0, 0], J[1, 1], -J[0, 1], -J[1, 2]
    mid = [(a * first[i + 1] - z) / u for i, z in enumerate(delta(first))]
    left = [
        (b * mid[i + 1] - u * first[i + 2] - z) / v for i, z in enumerate(delta(mid))
    ]
    rows = [sp.Matrix([first[i + 2], mid[i + 1], left[i]]) for i in range(2)]
    T = 2 * sp.eye(3) - J
    for _ in range(2):
        rows.insert(0, T * rows[0] - rows[1])
    while len(rows) < n:
        rows.append(T * rows[-1] - rows[-2])
    return sp.Matrix.hstack(*rows).tolist()


class Box:
    """Rational intervals for the inverse after the linear solve."""

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        check(lo <= hi, "Interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, o):
        return Box(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        v = [a * b for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        return Box(min(v), max(v))

    def __truediv__(self, o):
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError
        return self * Box(1 / o.hi, 1 / o.lo)


def uncertainty(solution, eps):
    eta = solution["inverse_norm"]
    if 21 * eps * eta >= 1:
        return "unresolved linear system"

    def enclose(key, factor):
        a = solution[key]
        error = (
            eta * eps * (factor + 21 * max(abs(x) for x in a)) / (1 - 21 * eps * eta)
        )
        return [Box(x - error, x + error) for x in a]

    try:
        boxes = divide(enclose("p", 64), enclose("q", 1))
    except ZeroDivisionError:
        return "unresolved division"
    return [[int(sp.floor(z.lo * 10**9)), int(sp.ceiling(z.hi * 10**9))] for z in boxes]


def run(ldc, archive=None):
    logs, prior = collect(ldc, archive)
    r, _, peer = logs[0, 1]
    sol = fit(r[:9], peer[3:6])
    J, gain = model(sol["p"], sol["q"])
    check(gain == 1, "Unexpected relative gain")
    altered = fit([7 * x for x in r[:9]], [3 * x for x in peer[3:6]])
    check(model(altered["p"], altered["q"]) == (J, Q(3, 7)), "Gain control")

    # First nine right readings constrain both ends by a quadratic in delta.
    def predict_left(y, q):
        d1 = delta(y)
        d2 = delta(d1)
        return [q[0] * y[i + 2] + q[1] * d1[i + 1] + q[2] * a for i, a in enumerate(d2)]

    check(predict_left(r, sol["q"]) == peer[2:-2], "Time transfer")
    wrong = sum(
        x != y for x, y in zip(predict_left(r, sol["q"]), peer[3:-1], strict=True)
    )
    check(wrong > 0, "Clock misalignment")
    shifted = fit(r[:9], peer[4:7])
    # Never infer stopping or wave speed from the earlier six samples.
    arms = []
    for w, row in logs.items():
        right, middle, left = row
        diag = fit(right[:9], left[3:6])
        check(forecast(J, right[:6], COUNT) == row, "Unseen ports or later reading")
        if diag["rank"] == 3:
            check(model(diag["p"], diag["q"]) == (J, gain), "Inconsistent generator")
        arms.append({"winds": w, "rank": diag["rank"], "oriented_increments": row})
    check([a["rank"] for a in arms] == [2, 3, 1, 3, 0, 3, 1, 3, 2], "Winding ranks")
    check(shifted["rank"] == 3 and shifted["q"] != sol["q"], "Shifted fit")
    residuals = [
        abs(x - y)
        for x, y in zip(predict_left(r, shifted["q"]), peer[3:-1], strict=True)
    ]
    check(sum(z != 0 for z in residuals) > 0, "Misaligned held transfer")
    return {
        "release": prior["release"],
        "manifests_sha256": prior["manifests_sha256"],
        "inputs_sha256": {
            str(p.relative_to(HERE.parents[2])): digest(p)
            for p in (
                HERE / "DESIGN.md",
                PRIOR,
                native.RAW,
                Path(native.__file__),
                HERE.parents[2] / "electric.py",
            )
        },
        "collider_sha256": {
            name: digest(ldc / "science/sphere_light" / name)
            for name in ("chart.py", "light.py")
        },
        "private_right_shared_private_left": TAPS,
        "outward_sign_multiplier": SIGNS,
        "withheld_wait": WAIT,
        "count": COUNT,
        "arms": arms,
        "solution": sol,
        "J": J.tolist(),
        "relative_gain": gain,
        "perturbed_gain": Q(3, 7),
        "errors_nano_units_ai_then_squared_bi": {
            str(eps): uncertainty(sol, eps)
            for eps in (Q(1, 10**6), Q(1, 10**8), Q(1, 10**12))
        },
        "misaligned_wrong_on_original": wrong,
        "misaligned_wrong_after_fit": sum(z != 0 for z in residuals),
        "misaligned_largest_discrepancy": str(max(residuals)),
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--ldc", type=Path, default=LDC)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run(args.ldc, args.archive)
    payload = json.dumps(result, indent=2, default=str) + "\n"
    if args.create:
        with OUT.open("x") as file:
            file.write(payload)
    check(OUT.read_text() == payload, "Receipt drift")
    print(result["J"], result["relative_gain"], result["misaligned_wrong_after_fit"])
    print("inverse norm", float(result["solution"]["inverse_norm"]))
    print(result["errors_nano_units_ai_then_squared_bi"])
