"""Two exterior exchange clocks on the stationary eight-crossing experiment."""

import argparse
from cmath import exp, phase
from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import swap_term
from .. import measure as enclosure

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
CLOCKS = [(645, 690), (646, 969)]
SUPPLIER = (645, 647)
OMIT = (688, 691)


def order(labels, tap):
    return swap_term(*(labels[x] for x in tap)).flux


def exchange(labels, e, edges, tap):
    x, y = tap
    j = edges.index(tuple(sorted(tap)))
    s = 1 if x < y else -1
    term = swap_term(labels[x], labels[y], s * e[j])
    labels[x], labels[y] = term.left, term.right
    e[j] = s * term.flux


def advance(c, e, b):
    b = b - c.T * e / 3
    return e + c * b / 3, b


def visibility(c, i, d, t):
    # Only the radiative projection of the clock kick loses visibility.
    chart = np.array(c, dtype=float)
    lam, u = np.linalg.eigh(chart.T @ chart)
    omega = np.sqrt(lam * (1 - lam / 36))
    theta = np.arccos(1 - lam / 18)
    occupation = d * d * (chart[i] @ u) ** 2 / (36 * lam * omega)
    return float(np.exp(occupation @ (np.cos(t * theta) - 1)))


def exits(v, angle):
    z = v * exp(1j * float(angle))
    # Both numbers are exchanged-order fractions, at 0 and pi/2.
    return [round((1 - z.real) / 2, 14), round((1 - z.imag) / 2, 14)]


def decode(pair):
    x, y = pair
    z = complex(1 - 2 * x, 1 - 2 * y)
    assert abs(z) > 0.96
    return phase(z)


def survey(c, edges, labels, e, clock, other):
    assert not any(c.T * e)
    i = edges.index(clock)
    d = order(labels, clock)
    loaded = e.copy()
    exchange(labels.copy(), loaded, edges, other)
    b = sp.zeros(c.cols, 1)
    r0, r1 = sp.zeros(c.rows), sp.eye(c.rows)
    transfer = 2 * r1 - c * c.T / 9
    extra, waits = 0, []
    for t in range(1, 4):
        extra -= d * (loaded[i] - e[i]) / 54
        angle = -(2 * t * d * e[i] + d * d * r1[i, i]) / 108
        v = visibility(c, i, d, t)
        plain = exits(v, angle)
        pilot = exits(v, angle + extra)
        assert abs(decode(plain) - float(angle)) < 1e-12
        assert abs(decode(pilot) - decode(plain) - float(extra)) < 1e-12
        waits.append(
            dict(
                count=t,
                phase=str(angle),
                rotation=str(extra),
                visibility=round(v, 12),
                plain=plain,
                pilot=pilot,
            )
        )
        loaded, b = advance(c, loaded, b)
        r0, r1 = r1, transfer * r1 - r0
    return dict(
        reader=clock,
        write=d,
        field=str(e[i]),
        launch=other,
        launch_write=order(labels, other),
        waits=waits,
    )


def single(c, edges, labels, e, tap):
    i = edges.index(tap)
    d = order(labels, tap)
    angle = -(2 * d * e[i] + d * d) / 108
    pair = exits(visibility(c, i, d, 1), angle)
    inferred = (-108 * decode(pair) - d * d) / (2 * d)
    assert abs(inferred - float(e[i])) < 1e-12
    return dict(
        reader=tap,
        write=d,
        field=str(e[i]),
        phase=str(angle),
        exits=pair,
        inferred=round(inferred, 11),
    )


def run(collider=None):
    raw = enclosure.OUT.read_bytes()
    receipt = json.loads(raw)
    assert json.loads(json.dumps(enclosure.run(collider))) == receipt
    support = json.loads(enclosure.support.OUT.read_bytes())
    _, edges, sites, d, c, inside, cut = enclosure.aperture(support["source"], True)
    row = receipt["records"]["lower"]
    assert cut == list(map(tuple, row["exchanges"])) and row["work"] == "1/9"
    owners = set(sum(CLOCKS, ()))
    assert (
        len(owners) == 4
        and owners.isdisjoint(sum(cut, ()))
        and owners.isdisjoint(inside)
    )
    labels = {int(x): v for x, v in row["labels"].items()}
    q = sp.Matrix([enclosure.native.Q[labels[x]] for x in sites])
    e = d[1:, :].T * (d[1:, :] * d[1:, :].T).inv() * q[1:, :]
    assert d * e == q and not any(c.T * e)

    def switch(omit=None):
        stocks, field = labels.copy(), e.copy()
        for tap in cut:
            if tap != omit:
                exchange(stocks, field, edges, tap)
        return stocks, field

    switched, after = switch()
    assert (after.dot(after) - e.dot(e)) / 36 == sp.Rational(row["work"])
    records = {}
    for name, stocks, field in [("before", labels, e), ("after", switched, after)]:
        surveys = [
            survey(c, edges, stocks, field, x, y) for x, y in (CLOCKS, CLOCKS[::-1])
        ]
        assert all(
            [w["rotation"] for w in s["waits"]] == ["0", "0", "1/486"] for s in surveys
        )
        records[name] = dict(
            clocks=surveys, supplier=single(c, edges, stocks, field, SUPPLIER)
        )
    assert records["before"]["clocks"] == records["after"]["clocks"]
    a, b = (records[key]["supplier"] for key in ("before", "after"))
    assert a["field"] == b["field"] and (a["write"], b["write"]) == (4, 3)
    missing, uneven = switch(OMIT)
    later, _ = advance(c, uneven, sp.zeros(c.cols, 1))
    control = single(c, edges, missing, later, CLOCKS[0])
    assert [
        *CLOCKS[0],
        str(later[edges.index(CLOCKS[0])] - e[edges.index(CLOCKS[0])]),
    ] in row["omit_H"]["exterior_changes"]
    count = 2**29
    radius = sqrt(log(2 * 56 / 0.01) / (2 * count))
    error = 2 * asin(2 * sqrt(2) * radius / 0.96)
    assert 2 * error < 1 / 486
    return dict(
        release=support["release"],
        run=support["run"],
        manifest_sha256=support["manifest_sha256"],
        enclosure_sha256=sha256(raw).hexdigest(),
        base=receipt["base"],
        work=row["work"],
        **records,
        omit=OMIT,
        after_one=control,
        marked=[0.5, 0.5],
        forecast=dict(trials_per_bank=count, banks=56, rotation_error=round(error, 12)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(text)
    assert text == OUT.read_text()
    print("Verified both clock directions, supplier response and omitted crossing.")
