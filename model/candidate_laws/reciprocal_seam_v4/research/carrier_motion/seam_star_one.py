"""One shared stop on the three-arm release, with no schedule or timing fit."""

import json
from fractions import Fraction
from itertools import chain, product
from math import sqrt

import numpy as np

from . import seam_star as s
from .registration import digest

E = Fraction(str(s.EPS))


def signed(pair):
    return [Fraction((v - u) * 2 * s.BAND, s.SHOTS) for u, v in zip(*pair, strict=True)]


def register(panel, cuts):
    a, b = panel["clock"]["passive"]
    trial = s.sr.ct.difference(b, a)
    out = {}
    for row in cuts:
        stamp = s.sr.ct.difference(row["clock"][0], a) / trial
        (j,) = [k for k in range(1, 1 + len(cuts)) if stamp.lo <= k <= stamp.hi]
        if j in out:
            raise ValueError("Repeated mark")
        out[j] = signed(row["current"])
    return [out[j + 1] for j in range(len(cuts))]


def calibrate(p, k):
    labs = sorted(t["leaf"] for t in p["pilot"])
    if labs != p["ports"] or set(k["ports"]) & set(labs):
        raise ValueError("Port ordering")

    def pilot(panel):
        table = {t["leaf"]: signed(t["records"][0]) for t in panel["pilot"]}
        return np.array([table[key] for key in labs]).T

    h, r = pilot(p) + np.eye(3, dtype=int), pilot(k)
    b = np.rint(h.astype(float) @ np.linalg.pinv(r.astype(float))).astype(int)
    err = h - b @ r
    radii = [
        max(map(abs, row)) + 4 * E * (1 + int(abs(t).sum()))
        for row, t in zip(err, b, strict=True)
    ]
    if max(radii) > Fraction(3, 10**6):
        raise ValueError("Inconsistent first responses")
    return b, radii


def determinant(box, costs):
    # Multilinearity puts every extremum on a vertex. All input bins are exact.
    def values():
        for mask in product((-1, 1), repeat=9):
            a, b, c, d, e, f, g, h, i = [
                x + t * r
                for x, t, r in zip(
                    chain.from_iterable(box), mask, 3 * costs, strict=True
                )
            ]
            yield a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    corners = list(values())
    bound = min(corners), max(corners)
    if bound[0] <= 0 <= bound[1]:
        raise ValueError("A plane remains possible")
    return bound


def read(panels, unlabelled, marked):
    p, k = panels
    b, radii = calibrate(p, k)

    def joint(a, z):
        return (b @ z - a).tolist()

    def followup(rows):
        return joint(*(signed(t["current"]) for t in rows))

    moves = [
        joint(*pair)
        for pair in zip(*(register(t, t["cuts"]) for t in panels), strict=True)
    ]
    determinants = determinant(moves[:3], radii)
    blind = followup(unlabelled)
    changed = followup(marked)
    return b, radii, moves, determinants, blind, changed


def make():
    data = json.loads(s.INPUT.read_bytes())
    survey = json.loads(s.sr.INPUT.read_bytes())
    assert data["manifest_sha256"] == survey["manifest_sha256"]
    assert data["field_trials"] == s.SHOTS and data["band"] == s.BAND
    assert data["terminal_trials"] == s.sr.cm.N
    b, radii, moves, determinants, blind, changed = read(
        data["panels"], data["unlabelled"], data["mark_then_return"]
    )
    scale = min(map(abs, determinants))
    volumes = []
    for panel in data["panels"]:
        _, _, metric = s.sr.survey(survey["survey"], panel["home"])
        low = metric - 3 * s.sr.cm.GRAM * np.eye(3)
        assert min(np.linalg.eigvalsh(low)) > 0
        volumes.append(float(scale) * sqrt(np.linalg.det(low)))

    def prediction(transfers):
        y = [sum(row) for row in zip(*transfers, strict=True)]
        cost = [len(transfers) * r for r in radii]
        return {
            "predicted": list(map(float, [1 - sum(y), *y])),
            "radii": list(map(float, [sum(cost), *cost])),
        }

    # Fix every prediction before consulting any of the reserved locations.
    last = prediction([*moves[:-1], changed])
    rows = [prediction(moves[:k]) for k in range(1, len(moves) + 1)]
    rows.extend([prediction([blind]), last])
    locations = [data["panels"][0]["home"], *data["panels"][0]["ports"]]
    bins = data["reserve_unlabelled"]
    score = s.score(
        {"locations": locations, "cuts": rows},
        [*data["reserve"], bins, data["reserve_marked"]],
    )
    # Relative lengths, conditional on the direction of the mean current.
    occ = [Fraction(x, data["terminal_trials"]) for x in bins["counts"][1:]]
    delta = Fraction(str(s.BIN))
    gains = []
    for q, r, v in zip(blind, radii, occ, strict=True):
        if min(q - r, v - delta) <= 0:
            raise ValueError("Unresolved bearing")
        gains.append(((q - r) / (v + delta), (q + r) / (v - delta)))
    return {
        "manifest_sha256": data["manifest_sha256"],
        "signs_sha256": digest(s.INPUT),
        "ruler_sha256": digest(s.sr.INPUT),
        "matrix": b.tolist(),
        "radii": list(map(float, radii)),
        "moves": [list(map(float, x)) for x in moves],
        "determinant": list(map(float, determinants)),
        "six_times_volume_lower": volumes,
        "mixed": list(map(float, blind)),
        "marked": list(map(float, changed)),
        "held": score,
        "length_ratios_to_first": [
            [float(u / gains[0][1]), float(v / gains[0][0])] for u, v in gains[1:]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
