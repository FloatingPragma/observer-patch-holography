#!/usr/bin/env python3
"""Row 19 headline check: extra gravity from shared records, offline.

Standard library only.  Run from this directory:

    python3 -I -B headline.py
    python3 -I -B headline.py --mutations

The script recomputes, from the deposited receipts in data/, every exact number
that the particle-free route of row 19 uses:

1. the connected modular charge ln(2)/66 of the two guards, with both single
   load distributions fixed, and its sign reversal;
2. the counting ceiling H(p) + sum p log d = log N - D(p||p*) on the 132 fine
   openings, the exact fall of the boundary term by the modular charge and the
   exact stationarity of the whole record on the count;
3. the joint-entropy fall of 0.130812 nats and the modular contrast -log(3)/4 of
   the two-collar portfolios;
4. the five-reader decoder of the static source, (j0 + 3k) / 2, and the cold
   value j0 / 2;
5. the radial integral 5 j0 R^3 / (8 pi eta l^4 r^2) of a uniform cold source;
6. the clock, release and light numbers of the declared clock-pair material.

A failed gate exits with status 1.  --mutations alters the inputs in ways a
reader must refuse and checks that each alteration fails a gate.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

TOL = 1e-12


class Gate(Exception):
    pass


def check(cond: bool, label: str) -> None:
    if not cond:
        raise Gate(label)


def flat(t):
    return [x for row in t for x in row]


def marginals(t):
    rows = [sum(r) for r in t]
    cols = [sum(t[i][j] for i in range(3)) for j in range(3)]
    return rows, cols


def connected_change(ref, prep):
    """Change of <K> with K(a,b) = log[pA(a) pB(b) / p(a,b)] of the reference."""
    n = sum(flat(ref))
    ra, ca = marginals(ref)
    total = 0.0
    for i in range(3):
        for j in range(3):
            dp = (prep[i][j] - ref[i][j]) / n
            if dp == 0:
                continue
            check(ref[i][j] > 0, "preparation leaves the support of the reference")
            k = math.log((ra[i] / n) * (ca[j] / n) / (ref[i][j] / n))
            total += dp * k
    return total


def boundary_term(prep, d):
    n = sum(flat(prep))
    return sum((prep[i][j] / n) * math.log(d[i][j]) for i in range(3) for j in range(3) if prep[i][j])


def entropy(p):
    return -sum(x * math.log(x) for x in p if x > 0)


def relative_entropy(p, q):
    return sum(x * math.log(x / y) for x, y in zip(p, q) if x > 0)


def guards(g):
    ref, pos, neg = g["reference_counts"], g["positive_counts"], g["negative_counts"]
    n = g["prepared_words"]
    for t in (ref, pos, neg):
        check(sum(flat(t)) == n, "a table does not hold the 132 prepared openings")
    check(marginals(ref) == marginals(pos) == marginals(neg), "a single guard's distribution changes")
    charge = connected_change(ref, pos)
    charge_neg = connected_change(ref, neg)
    target = math.log(2) * float(Fraction(g["charge_in_units_log2"]))
    check(abs(charge - target) < TOL, "connected charge differs from the receipt")
    check(abs(charge - math.log(2) / 66) < TOL, "connected charge is not ln(2)/66")
    check(abs(charge_neg + math.log(2) / 66) < TOL, "the reversed preparation is not -ln(2)/66")
    # counting ceiling with d = reference counts, N = 132, p* = d / N
    d = ref
    pstar = [x / n for x in flat(ref)]
    out = {}
    for name, prep, k in (("positive", pos, charge), ("reversed", neg, charge_neg)):
        p = [x / n for x in flat(prep)]
        dB = boundary_term(prep, d) - boundary_term(ref, d)
        check(abs(dB + k) < TOL, f"{name}: boundary term does not move by minus the modular charge")
        ceiling = entropy(p) + boundary_term(prep, d)
        check(abs(ceiling - (math.log(n) - relative_entropy(p, pstar))) < TOL, f"{name}: counting ceiling identity fails")
        # exact stationarity of the whole record on the count: s + eta a = 0 with s = <K*> change
        kstar = [(-math.log(x) if x > 0 else 0.0) for x in pstar]
        s = sum((pi - qi) * ki for pi, qi, ki in zip(p, pstar, kstar))
        check(abs(s + dB) < TOL, f"{name}: stationarity on the count fails")
        out[name] = {"modular_charge_nats": k, "boundary_term_change_nats": dB,
                     "entropy_change_nats": entropy(p) - entropy(pstar),
                     "relative_entropy_to_reference_nats": relative_entropy(p, pstar)}
    check(Fraction(g["two_independent_charge_in_log2"]) == 2 * Fraction(g["charge_in_units_log2"]),
          "two independent preparations do not add")
    lo, hi = (Fraction(x) for x in g["sharp_range_in_units_log2"])
    check(lo <= Fraction(g["charge_in_units_log2"]) <= hi, "charge outside its attainable range")
    check(g["sharp_field_and_collar_law_equal"] is True, "electric and collar laws differ")
    check(g["touching_material_energy_contrast"] == 0, "touching material energy contrast is nonzero")
    return out


def portfolios(two_collar, meter):
    ind = [x / 16 for x in two_collar["independent"]]
    cor = [x / 16 for x in two_collar["correlated"]]
    check([x / 16 for x in meter["portfolios"][0]] == ind, "portfolio tables disagree")
    check([x / 16 for x in meter["portfolios"][1]] == cor, "portfolio tables disagree")
    check(abs(ind[0] + ind[1] - 0.5) < TOL and abs(cor[0] + cor[1] - 0.5) < TOL, "a single sign is not fair")
    dH = entropy(cor) - entropy(ind)
    check(abs(dH - two_collar["entropyChangeNats"]) < 1e-11, "joint entropy change differs from the receipt")
    check(abs(dH + 0.130812035941) < 1e-11, "joint entropy change is not -0.130812 nats")
    # modular score on the three-quarters reference, words in order 00, 01, 10, 11
    px = [cor[0] + cor[1], cor[2] + cor[3]]
    py = [cor[0] + cor[2], cor[1] + cor[3]]
    score = [-math.log(cor[w] / (px[w // 2] * py[w % 2])) for w in range(4)]
    dK = sum((c - i) * s for c, i, s in zip(cor, ind, score))
    check(abs(dK + math.log(3) / 4) < TOL, "modular contrast is not -log(3)/4")
    w = score
    check(abs(dK - (w[0] - w[1] - w[2] + w[3]) / 8) < TOL, "fixed-reading rule fails")
    return {"joint_entropy_change_nats": dH, "modular_contrast_three_quarter_reference_nats": dK}


def decoder(q):
    return (q[1] + q[2] + q[3] + q[4]) / 8 - 1.5 * q[0]


def five_readers():
    gammas = [1, 2, 2, 2, 2]
    for j0, k in ((1.0, 0.0), (0.3, -0.1), (-2.0, 0.7)):
        q = [j0 * g * g + k * (g * g - 1) for g in gammas]
        check(abs(decoder(q) - (j0 + 3 * k) / 2) < TOL, "decoder does not return (j0 + 3k)/2")
    q = [g * g for g in gammas]
    check(abs(decoder(q) - 0.5) < TOL, "cold decoder is not j0/2")
    # error factor two: contractions within 1 give at most 2, attained by -1, 1, 1, 1, 1
    check(abs(decoder([-1, 1, 1, 1, 1]) - 2) < TOL, "the factor two is not attained")
    return {"cold_static_source_per_unit_contrast_over_eta_C": 0.5}


def uniform_cold(j0=0.37, eta=1.3, ell=0.9, R=2.0, r=5.0):
    C = 4 * math.pi * ell ** 4 / 15
    rho = j0 / (2 * eta * C)
    steps = 20000
    h = R / steps
    integral = sum(rho * ((i + 0.5) * h) ** 2 * h for i in range(steps))
    value = integral / r ** 2
    closed = 5 * j0 * R ** 3 / (8 * math.pi * eta * ell ** 4 * r ** 2)
    check(abs(value - closed) < 1e-8 * abs(closed), "radial integral differs from 5 j0 R^3/(8 pi eta l^4 r^2)")
    return {"closed_form": closed}


def clock_pair():
    G = Fraction(1, 4)
    out = {}
    for name, M in (("ordinary", Fraction(1, 3)), ("held", Fraction(1, 3) + Fraction(8, 33))):
        m = G * M
        ratio_sq = (1 - 2 * m / 2) / (1 - 2 * m / 4)
        accel = -m / 4
        out[name] = {"mass_length": str(m), "frequency_ratio_squared_2_to_4": str(ratio_sq),
                     "release_second_derivative_at_2": str(accel)}
    check(out["ordinary"]["mass_length"] == "1/12" and out["held"]["mass_length"] == "19/132", "mass lengths")
    check(out["ordinary"]["frequency_ratio_squared_2_to_4"] == "22/23", "ordinary clock ratio")
    check(out["held"]["frequency_ratio_squared_2_to_4"] == "226/245", "held clock ratio")
    check(out["ordinary"]["release_second_derivative_at_2"] == "-1/48", "ordinary release")
    check(out["held"]["release_second_derivative_at_2"] == "-19/528", "held release")
    dmod = float(Fraction(8, 33)) * math.log(5 / 16)
    check(abs(dmod + 0.281976) < 5e-7, "modular change of the reference comparison")
    out["reference_modular_change_nats"] = dmod
    return out


def load():
    g = json.loads((DATA / "guards.json").read_text())
    tc = json.loads((DATA / "two-collar-source.json").read_text())
    om = json.loads((DATA / "overlap-meter.json").read_text())
    return g, tc, om


def run(g, tc, om):
    return {
        "guards": guards(g),
        "portfolios": portfolios(tc, om),
        "five_readers": five_readers(),
        "uniform_cold_source": uniform_cold(),
        "clock_pair_material": clock_pair(),
    }


def mutations(g, tc, om) -> int:
    cases = []

    def m1(g):
        g["positive_counts"][0][1] += 1
        g["positive_counts"][1][1] -= 1
    cases.append(("a single guard's distribution moved", m1, "g"))

    def m2(g):
        g["positive_counts"], g["negative_counts"] = g["negative_counts"], g["positive_counts"]
    cases.append(("positive and reversed preparations swapped", m2, "g"))

    def m3(g):
        g["charge_in_units_log2"] = "1/33"
    cases.append(("receipt charge doubled", m3, "g"))

    def m4(g):
        g["reference_counts"][1][1] += 2
        g["reference_counts"][0][1] -= 1
        g["reference_counts"][2][1] -= 1
    cases.append(("reference table altered", m4, "g"))

    def m5(tc):
        tc["correlated"] = [7, 1, 1, 7]
    cases.append(("portfolio changed", m5, "tc"))

    def m6(g):
        g["two_independent_charge_in_log2"] = "1/66"
    cases.append(("independent preparations fail to add", m6, "g"))

    failures = 0
    for label, fn, which in cases:
        gg, tt = json.loads(json.dumps(g)), json.loads(json.dumps(tc))
        fn(gg if which == "g" else tt)
        try:
            run(gg, tt, om)
        except Gate as e:
            print(f"refused  {label}: {e}")
            continue
        print(f"ACCEPTED {label}")
        failures += 1
    return failures


def main() -> int:
    g, tc, om = load()
    try:
        result = run(g, tc, om)
    except Gate as e:
        print(f"FAIL: {e}")
        return 1
    print(json.dumps(result, indent=1, default=str))
    if "--mutations" in sys.argv:
        bad = mutations(g, tc, om)
        if bad:
            print(f"FAIL: {bad} altered input(s) accepted")
            return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
