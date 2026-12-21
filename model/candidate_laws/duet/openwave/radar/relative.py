"""Calibrate a moving probe against two neutral repairs, using probabilities only."""

from copy import deepcopy
import json
from math import exp, log, prod
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from . import bill, generate

OUT = Path(__file__).with_suffix(".json")
EXITS = ((15, 6), (19, 9), (1, 2))


def close(x, y):
    assert abs(x / y - 1) < 1e-12, (x, y)


def price_free(sim, face):
    """Only home 15's reply rates before and after two neutral corrections."""
    cut = deepcopy(sim)
    home = 15
    payee = sim.face_homes[face].index(home)
    p = [float(bill.observed(deepcopy(cut), home))]
    for _ in range(2 if face == 9 else 1):
        cut.compare(law.Opportunity("face", face, payee), Branch([0] * 5))
        p.append(float(bill.observed(deepcopy(cut), home)))
    return p


def address(*homes):
    # First prescribed shared event at every pending home.
    _, actors, _, _ = generate.table()
    return 13 / int(np.isin(actors, homes).any(axis=1).sum())


def probabilities(sim, h, j):
    bit = int((h > j) != (sim.load[h] == 0))
    op = event(sim, sorted((h, j)), bit)
    assert generate.table()[0].count(op) == 13
    outcomes = []
    for move in (False, True):
        copy = deepcopy(sim)
        _, answers = bill.contact(copy, h, j, move)
        rate = prod(a["probabilities"][0] for a in answers[:2])
        outcomes.append((float(rate), copy))
    close(outcomes[0][0], outcomes[1][0])
    return outcomes


def path(sim, j, k):
    (_, _), (first, arrival) = probabilities(sim, 5, j)
    (hold, _), (next_move, _) = probabilities(arrival, j, k)
    exposure = address(5, j, k) * address(j, k)
    # Cross-check the next acceptance from local measurements at the two homes.
    g = float(bill.observed(deepcopy(arrival), j))
    d = float(bill.observed(deepcopy(sim), k))
    close(g * d, next_move)
    return dict(
        next_peer=k,
        first=address(5, j) * first,
        second=exposure * first * next_move,
        hold=exposure * first * hold,
        arrival_ready=g,
        peer_ready=d,
    )


def run(graph, sign, laps=2):
    launches = []
    panels = []
    for s in (1, -1):
        opening = bill.sources(graph, (1, s), sign, (2, laps))
        f9 = price_free(opening, 9)
        f5 = price_free(opening, 5)
        # Homes 6 and 1 take part again after release. Keep tag 4 explicitly.
        for h, j in ((11, 16), (16, 6), (6, 0), (0, 1), (1, 5)):
            bit = int((h > j) != (sign < 0))
            op = event(opening, sorted((h, j)), bit)
            rec, _ = opening.compare(op, Branch([0, 0, 0, 4]))
            assert rec["outcome"] == "odd" and opening.load[j] == 1 + sign
        launches.append(opening)
        directions = {str(j): path(opening, j, k) for j, k in EXITS}
        panels.append(dict(source=s, neutral=f9, held=f5, exits=directions))
    a, b = launches
    assert set(a.mesh.port) == {0, 1, 5}
    for x, y in (
        (a.reserve2, b.reserve2),
        (a.load, b.load),
        (a.electric**2, b.electric**2),
    ):
        assert np.array_equal(x, y)
    for x, y in zip(a.hands, b.hands, strict=True):
        close(abs(np.vdot(x, y)), 1)
    x, y = panels
    for p, q in zip(x["neutral"], y["neutral"], strict=True):
        close(p, q)
    for j in ("15", "19", "1"):
        left, right = (panel["exits"][j] for panel in panels)
        for key in ("first", "peer_ready"):
            close(left[key], right[key])
        close(
            left["second"] / right["second"],
            left["arrival_ready"] / right["arrival_ready"],
        )
        close(left["second"] / right["second"], left["hold"] / right["hold"])
    close(x["exits"]["1"]["second"], y["exits"]["1"]["second"])

    # Blind inversion. Do not read reserves, bills, turn settings or calibration slope.
    def ratio(j):
        return x["exits"][j]["second"] / y["exits"][j]["second"]

    D = ratio("15") / ratio("19")
    Z = x["held"][1] / y["held"][1]
    if laps == 1:
        return dict(panels=panels, D=D, Z=Z)
    r0, r1, r2 = x["neutral"]
    u, w = log(r1 / r0), log(r2 / r1)
    assert u < w < 0
    K = w - 3 * u
    z = 5 * log(D) / K
    close(z, sign)
    close(ratio("15"), exp(K * sign / 10))
    close(ratio("19"), exp(-K * sign / 10))
    half_limit = exp(K / 10)
    assert max(D, 1 / D) > half_limit
    # Independent payoff at face 5. Sign-corrected ratios must agree.
    close(D**3 * Z ** (8 * sign), 1.0)
    return dict(
        sign=sign,
        panels=panels,
        D=D,
        neutral_scale=K,
        estimated=z,
        half_limit=half_limit,
        Z=Z,
    )


def resolution(panel, rng):
    """One independent conditional sample per rate, with simultaneous bounds."""
    x, y = panel["panels"]
    rates = x["neutral"] + [
        a["exits"][j]["arrival_ready"] for a in (x, y) for j in ("15", "19")
    ]
    n = 131072
    counts = rng.binomial(n, rates).tolist()
    # K = 3 log r0 - 4 log r1 + log r2.
    bounds = [binomtest(k, n).proportion_ci(1 - 0.01 / 14) for k in counts]

    def interval(coeff):
        values = []
        for side in (0, 1):
            values.append(
                sum(
                    c * log(b[side if c >= 0 else 1 - side])
                    for c, b in zip(coeff, bounds, strict=True)
                )
            )
        return values

    K = interval([3, -4, 1, 0, 0, 0, 0])
    d = interval([0, 0, 0, 1, -1, -1, 1])
    assert K[0] > 0
    ratios = [5 * a / b for a in d for b in K]
    return dict(n=n, yes=counts, lower=min(ratios), upper=max(ratios))


def mixture(panel, test):
    """Compare absolute next replies after one or two laps in both orientations."""

    def arrivals(case, home):
        return [p["exits"][home]["arrival_ready"] for p in case["panels"]]

    ratios = {}
    for home in ("15", "19"):
        r = prod(arrivals(panel, home)) / prod(arrivals(test, home))
        close(r, 1)
        ratios[home] = r
    # Equal effective weights at half and three halves have the same sign ratios.
    t = panel["neutral_scale"] / 40

    def alternative(n):
        return sum(exp(n * t * z) for z in (0.5, 1.5)) / 2

    for n in (1, 2):
        close(alternative(n) / alternative(-n), exp(2 * n * t))
    contrast = alternative(2) * alternative(-2) / (alternative(1) * alternative(-1))
    assert contrast > 1.0029
    return dict(products=ratios, alternative=contrast)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    result = [run(graph, s) for s in (1, -1)]
    close(result[0]["D"] * result[1]["D"], 1.0)
    rng = np.random.Generator(np.random.PCG64(202612220629))
    for panel in result:
        panel["sample"] = resolution(panel, rng)
        lo, hi = (panel["sample"][k] for k in ("lower", "upper"))
        assert lo <= panel["sign"] <= hi and (lo > 0.5 or hi < -0.5)
        test = run(graph, panel["sign"], 1)
        close(test["D"] ** 2, panel["D"])
        close(test["Z"] ** 3, panel["Z"])
        _, b, c = panel["panels"][0]["neutral"]
        d, e, f = test["panels"][0]["neutral"]
        close(e / d, c / b)
        close(e, f)
        panel["mixture"] = mixture(panel, test)
        panel["one_lap"] = test
    return result


def verify():
    data = collect()
    if not same(data, json.loads(OUT.read_text())):
        raise ValueError("Changed relative charge test")
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print([r["estimated"] for r in verify()])
