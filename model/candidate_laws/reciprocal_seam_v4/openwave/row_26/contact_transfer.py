"""Use the particle team's short DL trials to predict BK on the work launches."""

from fractions import Fraction as F
import json
from math import asin, hypot, log, sin, sqrt
from pathlib import Path

import numpy as np

from ..row_27 import return_pilot
from . import free_return as fr

INPUT = Path(__file__).with_name("contact_transfer_input.json")
OUT = Path(__file__).with_suffix(".json")
D, L = 1597177739, 1597177738


def replay(data, trial, *, balance_centre=False):
    """The particle preparation has D negative and L positive."""
    centre, leaf, *rest = trial["homes"]
    assert {centre, leaf} == {D, L}
    charges = {(1, 1): 1, (1, -3): 5, (1, 0): 4}
    labels = {v: charges[a, b] for v, a, b, _ in data["rows"] if v in trial["homes"]}
    if centre == D:
        labels[L] = 2
    slots = next(row[-1] for row in data["rows"] if row[0] == centre)
    ports = sorted((order, v, e) for v, _, order, e in slots if order > 0)
    assert [v for _, v, _ in ports] == [leaf, *rest]
    flux = [e for _, _, e in ports]
    flux[0] += trial["bias"]
    if balance_centre:
        # The centre has all three contacts. Close its flux on a later spectator.
        flux[-1] += fr.pw.CHARGE_THIRDS[labels[centre]] - sum(flux)
    guide = fr.pw.Sector([(centre, v) for _, v, _ in ports], labels, flux)
    if balance_centre:
        assert guide.exterior[guide.owners.index(centre)] == 0
    x = guide.evolve(1)
    hop = abs(x[guide.swaps[0, 0]]) ** 2
    odd = (1 - np.vdot(x, x[guide.swaps[0]]).real) / 2
    v = guide.evolve(3)
    stay = sum(
        abs(v[i]) ** 2
        for i, w in enumerate(guide.words)
        if w[guide.owners.index(leaf)] == labels[leaf]
    )
    return [float(z) for z in (hop, odd, stay)]


def read(p, o):
    """Return signed d/g, exchange phase and frequency on 0 < omega < pi/2."""
    r = (0.5 - o) / p
    w = asin(sqrt(p * (1 + r * r)))
    return r, w / hypot(1, r), w


def predict(g, d):
    w = hypot(g, d)
    p = (g * sin(w) / w) ** 2
    return [p, 0.5 - p * d / g, 1 - p]


def slope(q, r, x):
    """Derivative of the unlabelled binary entropy per unit of plus probability."""
    prob = (1 - x) * q + x * r
    return (r - q) * log((1 - prob) / prob)


def report():
    data = json.loads(INPUT.read_text())
    work = json.loads(fr.OUT.read_text())
    assert data["manifests"] == work["manifests"]
    c0, c1, a, b = data["trials"]
    assert [x["cohort"] for x in data["trials"]] == [95, 95, 200, 200]
    fits = [read(c["hop"], c["odd"]) for c in (c0, c1)]
    g = sum(x[1] for x in fits) / 2
    # Two DL biases one third apart on the first guide. No BK rates in this inversion.
    k = g * (fits[0][0] - fits[1][0])
    held = [predict(g, k * (2 + c["bias"])) for c in (a, b)]
    angular, forecast = [], []
    for case in work["cases"]:
        total = sum(map(F, case["six"]))
        W = k * (total - 11) / 9
        bk, dl = [read(*rates[:2]) for rates in case["early"]]
        angular.append([bk[2] / dl[2], bk[1] / dl[1]])
        forecast.append(predict(g, float(W))[:2])
    minus, zero, plus = [x[1] for x in forecast]
    assert abs(zero - 0.5) < 1e-12 and abs(minus + plus - 1) < 1e-12
    pilot = json.loads(return_pilot.OUT.read_text())
    assert set(pilot["held_P_blanks"]) == {"-1", "0"}
    return dict(
        source=data["source_digest"],
        exchange=g,
        work_unit=k,
        leaf_predictions=held,
        early_BK=forecast,
        raw_and_corrected_BK_over_DL=angular,
        entropy_per_plus=slope(minus, plus, 0.25),
        reversed_reference=slope(minus, plus, 0.75),
        entropy_per_work=slope(minus, plus, 0.25) / (2 * k),
        one_visit_sensitivity=2 * (minus - 0.5),
        optical_ratios=[s["late_ratio"] for s in pilot["routes"]],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
