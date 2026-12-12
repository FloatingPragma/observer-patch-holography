"""Weigh a released field channel from reciprocal readings in e/3.

With no arguments verify the archived result and all controls. --input accepts
a replacement pair of traces on the same calibrated receiver geometry.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
A = Q(1, 9)


@dataclass(frozen=True)
class Interval:
    """Closed rational bounds, including all rounding of the input readings."""

    low: Q
    high: Q

    def __add__(self, other):
        rhs = box(other)
        return Interval(self.low + rhs.low, self.high + rhs.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        rhs = box(other)
        products = [s*t for s in (self.low, self.high) for t in (rhs.low, rhs.high)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        rhs = box(other)
        if rhs.low <= 0 <= rhs.high:
            raise ValueError("Unresolved denominator")
        return self * Interval(1/rhs.high, 1/rhs.low)


def box(x, error=Q(0)):
    return x if isinstance(x, Interval) else Interval(Q(x)-error, Q(x)+error)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def bounds(x):
    """Round endpoints outwards to ten decimal places."""
    return [math.floor(x.low*10**10)/10**10, math.ceil(x.high*10**10)/10**10]


def read(samples, error=Q(0)):
    require(error >= 0 and len(samples) >= 8, "Need six appointments and a holdout")
    channels = [[], []]
    for i, rec in enumerate(samples):
        require(rec["tick"] == i, "Unpaired appointment")
        out, peer = ([int(v, 16) for v in rec[key+"_numerators_hex"]]
                     for key in ("outward", "peer"))
        require(len(out) == 2 and out == [-v for v in peer], "Reciprocal sign mismatch")
        for seq, value in zip(channels, (-out[0], out[1]), strict=True):
            x = Q(value, 9**i)
            seq.append(box(x, error) if error else x)
    return [[Q(0)] + [x-y for x, y in zip(seq[1:], seq)] for seq in channels]


def inverse(n, f):
    # F5 is predicted independently before the first two-path echo at F6.
    if not n[2] or not f[3]:
        raise ValueError("No resolved transmission")
    a = f[3]/n[2]
    z3 = (f[4]-a*n[3])/f[3]
    f5 = z3*f[4]-f[3]+a*(n[4]+2*a*f[3])
    z2 = (f[6]+f[4]-z3*f5-a*n[5]-2*a*a*f[4])/(a*a*f[3])-z3-2*a
    b = a+z3-z2
    return a, b, 2-z3-3*(a+b)


def propagate(near, a, b, mu):
    """Competing rules on the same quiet branch, driven solely from its mouth."""
    def z(d):
        return 2-d*a-(6-d)*b-mu
    far, left, tip, right = [[Q(0), Q(0)] for _ in range(4)]
    for drive in near[1:-1]:
        f, u, t, v = far[-1], left[-1], tip[-1], right[-1]
        far.append(z(3)*f-far[-2]+a*(drive+u+v))
        left.append(z(3)*u-left[-2]+a*(f+t+v))
        tip.append(z(1)*t-tip[-2]+a*u)
        right.append(z(2)*v-right[-2]+a*(u+f))
    return far


def fit(near, far):
    require(near[1] == far[1] == far[2] == 0, "Quiet opening violated")
    coeff = inverse(near, far)
    forecast = propagate(near, *coeff)
    for i, (y, x) in enumerate(zip(forecast, far, strict=True)):
        require(y == x, f"Far prediction failed at appointment {i}")
    return coeff


def signals(chart, arm, error):
    rows = chart["traces"][arm]
    taps = chart["receivers"]
    require(len(rows) >= 4, "Missing guide holdout")
    for i, r in enumerate(rows):
        require(r["n"] == i and len(r["outward"]) == len(taps)
                and list(map(Q, r["peer"])) == [-Q(v) for v in r["outward"]],
                "Unpaired guide records")
    return [None] + [[box(Q(v), error)-box(Q(u), error)
                      for u, v in zip(old["outward"], new["outward"], strict=True)]
                     for old, new in zip(rows, rows[1:])]


def four_receivers(chart):
    """Decode a complete wide trace, testing each local equation after calibration."""
    taps = [(r["from"], r["to"]) for r in chart["receivers"]]
    require(taps == [(1557806101, 1557806109), (1557806128, 1557806131),
                     (1557806105, 1557806107), (1557804600, 1557804552)],
            "Different receiver calibration")
    def exact(arm):
        return [[Q(0)]*4]+[[v.low for v in r] for r in signals(chart, arm, 0)[1:]]
    pilot, record = exact("pilot"), exact("forward")
    require(pilot[1][1:] == [0]*3 and pilot[1][0] and pilot[2][1] == pilot[2][2],
            "Pilot failed")
    a = pilot[2][1]/pilot[1][0]
    left, m, r, h = record[1]
    require(a > 0 and m and left != r, "Unresolved guide contrast")
    gap = 2-3*a-(record[2][0]-record[2][2])/(left-r)
    b = a+(sum(record[2][:3])-(2-gap)*(left+m+r)-a*h)/m
    mu = gap-4*b
    for i in range(1, len(record)-1):
        left, m, r, h = record[i]
        z = 2-gap-2*a
        predicted = [z*left+a*(m+r), (z+b-a)*m+a*(left+r+h), z*r+a*(left+m)]
        observed = [x+y for x, y in zip(record[i-1][:3], record[i+1][:3], strict=True)]
        require(predicted == observed, f"Guide prediction failed at appointment {i+1}")
    return a, gap, b, mu


def guide(charts, error):
    """Interval reduction of the Collider records, including the wider opening."""
    def prediction(chart):
        pilot = signals(chart, "pilot", error)
        a = pilot[2][1]/pilot[1][0]
        ring = signals(chart, "forward", error)
        gap = 2-(ring[2][0]-ring[2][2])/(ring[1][0]-ring[1][2])-3*a
        return a, gap, ring

    # Infer each opening separately. No transfer of the speed or the gap.
    small, wide = charts
    _, small_gap, ring = prediction(small)
    rest = 2-sum(ring[2])/sum(ring[1])
    a, gap, outside = prediction(wide)
    b = a+(sum(outside[2][:3])-(2-gap)*sum(outside[1][:3])-a*outside[1][3])/outside[1][1]
    if not error:
        require(small_gap == rest == gap, "Guide prediction failed")
    return a, gap, rest, b, gap-4*b


def alternative_guide(charts):
    """Change the restoring rule and match the original narrow gap exactly."""
    k = Q(1, 9)
    # Change each exposed side by -k/4 and the uniform term by k.
    # Every d=2 recurrence is identical. The d=3 diagonal shifts by -k/4.
    def launch(chart):
        for arm in ("pilot", "forward"):
            rows = chart["traces"][arm]
            yield [Q(v)-Q(u) for u, v in zip(rows[0]["outward"], rows[1]["outward"], strict=True)]

    def trial(chart, wide):
        pilot, first = launch(chart)
        a = A
        b = A-k/4
        def step(x):
            left, m, r = x[:3]
            z = 2-2*a-4*b-k
            return (z*left+a*(m+r), (z+(b-a if wide else 0))*m+a*(left+r+sum(x[3:])), z*r+a*(m+left))
        second = step(first)
        measured_a = step(pilot)[1]/pilot[0]
        gap = 2-(second[0]-second[2])/(first[0]-first[2])-3*measured_a
        narrow_prediction = (2-gap)*sum(first[:3])
        s2 = sum(second)
        require(gap == 4*A, "Changed law failed to match the guide gap")
        if not wide:
            require(s2 == narrow_prediction, "Narrow readings distinguish the matched laws")
            return {"gap": gap, "S2": s2, "mu": None}
        fitted_b = measured_a+(s2-narrow_prediction-measured_a*first[3])/first[1]
        inferred = gap-4*fitted_b
        require(inferred == k and s2-narrow_prediction == -Q(1, 108), "Missed planted gap")
        return {"gap": gap, "S2": s2, "delta": s2-narrow_prediction, "b": fitted_b, "mu": inferred}
    return [trial(charts[0], False), trial(charts[1], True)]


def check_failure(call, message):
    try:
        call()
    except ValueError as exc:
        require(message in str(exc), f"Unexpected rejection: {exc}")
        return str(exc)
    raise ValueError("Invalid input accepted")


def analyse():
    raw = (HERE/"ticks.ndjson").read_bytes()
    require(sha256(raw).hexdigest() == "721f575707eeabaa77b584d0f07f20268af2e70bf63dafa6067157d87f544466",
            "Wrong archive prefix")
    samples = [json.loads(line) for line in raw.splitlines()]
    n, f = read(samples)
    fitted = fit(n, f)
    require(fitted == (A, A, 0), "Changed archive result")
    models = {"uniform": (A, A, A), "edge": (A, A+A/3, 0),
              "compensated": (A, A-A/3, A), "propagation": (Q(1, 16), A, 0)}
    controls = {}
    for name, params in models.items():
        y = propagate(n, *params)
        observed = fit(n, y)
        require(observed == params, "Failed to separate "+name)
        controls[name] = {"a_b_mu": observed, "far_increments": y[1:]}
    for first, second in [(controls["uniform"]["far_increments"], controls["edge"]["far_increments"]),
                          (controls["compensated"]["far_increments"], f[1:])]:
        require(first[:5] == second[:5] and first[5]-second[5] == Q(1, 9**6),
                "Sixth-record discrimination failed")
    require(fit([-v for v in n], [-v for v in f]) == fitted, "Sign reversal changed inference")
    broken = [*samples]
    broken[3] = dict(broken[3], peer_numerators_hex=["0", "0"])
    failures = {"blank": check_failure(lambda: fit([Q(0)]*13, [Q(0)]*13), "transmission"),
                "peer": check_failure(lambda: read(broken), "sign mismatch")}
    for i in (5, 7, 12):
        altered = f.copy()
        altered[i] += Q(1, 9**i)
        failures[f"extra_input_{i}"] = check_failure(lambda: fit(n, altered), f"appointment {i}")

    guide_raw = (HERE/"guide.json").read_bytes()
    charts = json.loads(guide_raw)["charts"]
    require(four_receivers(charts[1]) == (A, 4*A, A, 0), "Wide trace failed")
    expect = [A, 4*A, 4*A, A, 0]
    require(guide(charts, 0) == tuple(box(x) for x in expect), "Guide inversion failed")
    # Errors are deterministic envelopes, conditional on the recurrence and the prepared blank.
    noise = {}
    for eps in (Q(1, 10**6), Q(1, 10**8)):
        arch = inverse(*read(samples, eps))
        ring = guide(charts, eps)
        require(all(v.low <= truth <= v.high for v, truth in zip(
            arch + ring, (*fitted, *expect), strict=True)), "Error bound excludes exact data")
        noise[str(eps)] = {"archive_a_b_mu": list(map(bounds, arch)),
                           "guide_a_gap_rest_b_mu": list(map(bounds, ring))}
    return {"run": "level202-r3000", "release": "20261203-electric-seams-v1",
            "manifest_sha256": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
            "prefix_sha256": sha256(raw).hexdigest(), "guide_sha256": sha256(guide_raw).hexdigest(),
            "near_increments": n[1:], "far_increments": f[1:], "a_b_mu": fitted,
            "controls": controls, "refusals": failures, "max_absolute_error_per_E": noise,
            "guide_control": alternative_guide(charts)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--save", action="store_true", help="Create a receipt, refusing overwrite")
    group.add_argument("--input", type=Path, help="Exact signed pair records in archive NDJSON format")
    group.add_argument("--guide", type=Path, help="Read wide pilot and forward records from guide JSON")
    args = parser.parse_args()
    if args.guide:
        wide = json.loads(args.guide.read_bytes())["charts"][1]
        print("a, guide gap squared, b, local gap squared:", *four_receivers(wide))
        return
    if args.input:
        n, f = read([json.loads(line) for line in args.input.read_bytes().splitlines()])
        print("a, b, squared chord gap:", *(str(x) for x in fit(n, f)))
        return
    text = json.dumps(analyse(), indent=2, default=str, allow_nan=False)+"\n"
    receipt = HERE/"readings.json"
    if args.save:
        with receipt.open("x") as stream:
            stream.write(text)
    else:
        require(receipt.read_text() == text, "Receipt mismatch")
    print("Uniform squared chord gap 0. Guide 4/9. Controls and predictions passed.")


if __name__ == "__main__":
    main()
