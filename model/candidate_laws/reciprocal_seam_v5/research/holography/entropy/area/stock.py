"""Invert the source law from X's public input reports on granted copies alone."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from math import log

from model.candidate_laws.reciprocal_seam_v5.dynamics import LOADS, price

from .. import boundary, records
from .seat import HERE, check


def observed(owners, route):
    """Use the reciprocal public load pair at X–Y. No stock charge is needed."""
    x, b, y = route[:3]
    ix = owners[x]["neighbors.u32"].index(y)
    row = owners[x]["rows.u8"]
    pair = row[4 + ix]
    own, peer = pair & 3, (pair >> 2) & 3
    grant = row[22] == 1
    check(own == 1 and peer <= 2, "unprotected input")
    # The observations above use X's own public report alone. Check against
    # independent reciprocal and sharp readouts only after fixing the result.
    iy = owners[y]["neighbors.u32"].index(x)
    other = owners[y]["rows.u8"][4 + iy]
    check((other & 3, (other >> 2) & 3) == (peer, own), "reciprocal load pair")
    check(pair >> 4 == other >> 4 == 2 * int(peer != 1), "public input contrast")
    check(
        LOADS[owners[x]["visits.u8"][2 + ix]] == own
        and LOADS[owners[y]["visits.u8"][2 + iy]] == peer,
        "sharp loads",
    )
    check(boundary.route(owners, route)["grant"] == grant, "independent admission")
    return {"X": x, "B": b, "Y": y, "incoming_Y": peer, "grant": grant}


def bank(y, d, z, x):
    """One source column, scored on two X registers and the disjoint Y meter."""
    counter = defaultdict(F)
    work, oriented = F(), F()
    for h, ph in boundary.terms(y, d):
        for s, ps in boundary.terms(h.left, z):
            for t, pt in boundary.terms(s.left, x):
                weight = ph * ps * pt
                counter[LOADS[s.left], LOADS[t.right] == 1] += weight
                work += weight * price(s)
                oriented += weight * s.flux
    check(sum(counter.values()) == 1 and not counter[1, False], "law support")
    return counter, work, oriented


def invert(q0, q2):
    """Input contains two exact conditional probabilities. No grant rate, labels or charge."""
    q = q0 + q2
    check(min(q0, q2) >= 0 and q <= F(1, 3), "outside admissible population")
    den = 1 + q
    return {
        "p": (4 * q0 / den, (1 - 3 * q) / den, 4 * q2 / den),
        "a": 1 / den,
        "W": q / (2 * den),
        "mean_YZ": 3 * (q0 - q2) / den,
    }


def infer(c):
    """Pass only the histogram among successes, then check held-out observations."""
    success = [c[i, True] for i in range(3)]
    conditional = [n / sum(success) for n in success]
    est = invert(conditional[0], conditional[2])
    check(est["a"] == sum(success), "grant prediction")
    return conditional, est


def entropy(probs):
    return -sum(float(p) * log(float(p)) for p in probs if p)


def mixture(columns, setting):
    p = setting["p"]
    c = defaultdict(F)
    work, oriented = F(), F()
    for w, (col, W, j) in zip(p, columns, strict=True):
        for k, v in col.items():
            c[k] += w * v
        work += w * W
        oriented += w * j
    conditional, est = infer(c)
    check(est["p"] == p and est["W"] == work == setting["W"], "unknown source")
    check(est["mean_YZ"] == oriented == setting["mean_YZ"], "sign prediction")
    ordered = [c[1, True], c[0, True], c[0, False], c[2, True], c[2, False]]
    check(
        ordered == [1 - (p[0] + p[2]) / 2, p[0] / 4, p[0] / 4, p[2] / 4, p[2] / 4],
        "stock law",
    )
    native = [F(24, 28), *([F(1, 28)] * 4)]
    dx = sum(
        float(i) * log(float(i / j)) for i, j in zip(ordered, native, strict=True) if i
    )
    hx = entropy(ordered)
    hz = entropy(p)
    check(
        abs(hx + 2 * log(24) * float(est["a"]) + dx - log(28) - log(24)) < 4e-15,
        "entropy ceiling",
    )
    check(dx <= setting["KL"] + 1e-13, "data processing")
    return {
        "incoming_on_grants": conditional,
        "predicted": est,
        "X_full": ordered,
        "H_X": round(hx, 13),
        "H_Z": round(hz, 13),
        "KL_X": round(dx, 13),
    }


def result():
    owners = records.read()
    reads = [observed(owners, route) for route in records.ROUTES]
    settings = boundary.mixtures()
    cases = None
    checked = 0
    for route in records.ROUTES:
        _, _, y, _, d = boundary.route(owners, route)["labels"]
        for x in range(1, 6):
            cols = [bank(y, d, z, x) for z in range(7)]
            check(all(c == cols[1] for c in cols[2:6]), "single label leaked")
            checked += len(cols)
            local = {
                k: mixture([cols[0], cols[1], cols[6]], s) for k, s in settings.items()
            }
            if cases is None:
                cases = local
            check(cases == local, "route dependence")
    return {
        "manifest_sha256": records.PIN,
        "recorded": reads,
        "sharp_columns_checked": checked,
        "X_full_order": [
            "1 granted",
            "0 granted",
            "0 refused",
            "2 granted",
            "2 refused",
        ],
        "predictions": cases,
        "H_Z_minus_H_X_slope_per_W": round(4 * log(25 / 24), 13),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(result(), indent=2, allow_nan=False, default=str) + "\n"
    dest = HERE / "stock.json"
    if args.write:
        dest.write_text(receipt)
    else:
        check(dest.read_text() == receipt, "stale stock receipt")
    print("Five public input reports and 175 source columns checked.")
