"""Check exact outlet equations, positive-gain identifiability and a held forecast."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, lcm
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import tickets

SITES = tuple(range(32, 38))
DONORS = tuple(range(38))


def load(name):
    part = json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))
    assert part["planSHA256"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    return part


def read(parts, partial=False):
    rows = {}
    for p in parts:
        for a in p["arms"]:
            key = (a["background"], a["donor"], a["dose"])
            assert key not in rows
            rows[key] = tickets(a)[0]
    out = []
    for s in DONORS:
        measured = {}
        for bg in ("L", "R"):
            base = rows[bg, None, 0]
            one = rows[bg, s, 1]
            assert base.keys() < one.keys()
            (m,) = one.keys() - base.keys()
            measured["m" + bg] = one[m]
            if not partial:
                two = rows[bg, s, 2]
                assert one.keys() < two.keys()
                (p,) = two.keys() - one.keys()
                measured["p" + bg] = two[p]
        out.append(dict(seed=parts[0]["seed"], donor=s, endpoints=measured))
    assert len(rows) == (78 if partial else 154)
    return out


def locations(row):
    return {k: t["site"] for k, t in row["endpoints"].items()}


def equation(row):
    pairs = locations(row)
    return [
        int(i == pairs["mR"])
        + int(i == pairs["pR"])
        - int(i == pairs["mL"])
        - int(i == pairs["pL"])
        for i in SITES
    ]


def reduce_rows(rows):
    matrix = [list(map(Fraction, r)) for r in rows]
    pivots = []
    for col in range(len(SITES)):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        basis = [q / scale for q in matrix[rank]]
        for i, row in enumerate(matrix):
            if i != rank and row[col]:
                matrix[i] = [q - row[col] * v for q, v in zip(row, basis)]
        matrix[rank] = basis
        pivots.append(col)
    return pivots, matrix[: len(pivots)]


def basis(matrix):
    pivots, rref = reduce_rows(matrix)
    null = []
    for col in range(len(SITES)):
        if col in pivots:
            continue
        vec = [Fraction(i == col) for i in range(len(SITES))]
        for k, i in enumerate(pivots):
            vec[i] = -rref[k][col]
        den = lcm(*(q.denominator for q in vec))
        num = [int(q * den) for q in vec]
        div = gcd(*num)
        null.append([q // div for q in num])
    assert all(sum(a * b for a, b in zip(f, q)) == 0 for f in null for q in matrix)
    return len(pivots), null


def graph(rows):
    groups = [{u} for u in SITES]
    forest = []
    for r in rows:
        e = locations(r)
        if e["mL"] != e["mR"]:
            continue
        assert r["endpoints"]["mL"] == r["endpoints"]["mR"]
        source = next(g for g in groups if e["pL"] in g)
        dest = next(g for g in groups if e["pR"] in g)
        if source != dest:
            forest.append(
                dict(
                    seed=r["seed"],
                    donor=r["donor"],
                    sameMissing=e["mL"],
                    added=[e["pL"], e["pR"]],
                )
            )
            source.update(dest)
            groups.remove(dest)
    assert len(forest) == len(SITES) - len(groups)
    return sorted(sorted(g) for g in groups), forest


def outcomes(row, f):
    e = locations(row)
    return [f[e[p + "R"] - 32] - f[e[p + "L"] - 32] for p in ("m", "p")]


def possible_orders(rows, groups):
    # Equalities, strict order and ties suffice when every donor may set a positive gain.
    orders = []
    for n in range(1, len(groups) + 1):
        for levels in product(range(n), repeat=len(groups)):
            if len(set(levels)) != n:
                continue
            by_site = {site: level for g, level in zip(groups, levels) for site in g}
            f = [by_site[u] for u in SITES]
            if all(
                (a == b == 0) or a * b < 0
                for a, b in (outcomes(row, f) for row in rows)
            ):
                orders.append(f)
    return orders


def survey(rows):
    matrix = [equation(r) for r in rows]
    rank, null = basis(matrix)
    keep = []
    for r, a in zip(rows, matrix):
        if len(reduce_rows([k["equation"] for k in keep] + [a])[0]) > len(keep):
            keep.append(
                dict(seed=r["seed"], donor=r["donor"], sites=locations(r), equation=a)
            )
    assert len(keep) == rank and basis([c["equation"] for c in keep]) == (rank, null)
    components, forest = graph(rows)
    return dict(
        rank=rank,
        integerNullBasis=null,
        minimumRankCertificate=keep,
        sameMissing=sum(locations(r)["mL"] == locations(r)["mR"] for r in rows),
        equalScoreComponents=components,
        minimumForest=forest,
        admissibleWeakOrders=possible_orders(rows, components),
    )


def plan():
    names = ("calibration", "held-reference")
    cal, ref = (load(k) for k in names)
    assert (cal["seed"], ref["seed"]) == (1901, 1879)
    evidence = read([cal])
    train = survey(evidence)
    held = read([ref], partial=True)
    forecasts = []
    for f in train["integerNullBasis"]:
        if len(set(f)) == 1:
            continue
        for r in held:
            m = locations(r)
            shift = f[m["mL"] - 32] - f[m["mR"] - 32]
            pairs = [
                [u, v] for u in SITES for v in SITES if f[v - 32] - f[u - 32] == shift
            ]
            forecasts.append(
                dict(
                    scores=f,
                    donor=r["donor"],
                    predictedAddedShift=shift,
                    permittedAddedPairs=pairs,
                )
            )
    checksum = {
        k + ".json.gz": sha256((HERE / (k + ".json.gz")).read_bytes()).hexdigest()
        for k in names
    }
    return dict(
        inputSHA256=checksum, seed=cal["seed"], training=train, forecasts=forecasts
    )


def report():
    stored = json.loads((HERE / "forecast.json").read_bytes())
    assert plan() == stored
    calibration = read([load("calibration")])
    held = read([load("held-reference"), load("held-double")])
    assert all(r["seed"] == 1879 for r in held)
    checks = []
    for p in stored["forecasts"]:
        r = held[p["donor"]]
        y = outcomes(r, p["scores"])[1]
        e = locations(r)
        passes = [e["pL"], e["pR"]] in p["permittedAddedPairs"]
        assert passes == (y == p["predictedAddedShift"])
        checks.append(
            dict(
                scores=p["scores"], donor=p["donor"], actualAddedShift=y, passes=passes
            )
        )
    fixed = [1, 0, 0, 0, -1, 0]
    old = [outcomes(rows[8], fixed) for rows in (calibration, held)]
    assert old == [[2, -1], [0, -1]]
    return dict(
        outlets=SITES,
        calibration=stored["training"],
        held=survey(held),
        combined=survey(calibration + held),
        heldForecasts=checks,
        publishedDonor8FixedScoreCheck=old,
        rows=calibration + held,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("forecast", "results"))
    cli.add_argument("--record", action="store_true")
    settings = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    data = plan() if settings.stage == "forecast" else report()
    text = json.dumps(data, indent=2) + "\n"
    dst = HERE / (settings.stage + ".json")
    if settings.record:
        dst.write_text(text)
    assert text == dst.read_text()
    summaries = (
        [data["training"]]
        if settings.stage == "forecast"
        else [data[k] for k in ("calibration", "held", "combined")]
    )
    for s in summaries:
        print(
            "rank",
            s["rank"],
            "basis",
            s["integerNullBasis"],
            "components",
            s["equalScoreComponents"],
            "weak orders",
            s["admissibleWeakOrders"],
            "forest",
            s["minimumForest"],
        )
