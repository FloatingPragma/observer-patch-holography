"""Does changing the delivery change the return of an independent signal?

The electric comparisons are simulated follow-ups on the sealed Level 2
enrolments of tap_join. All advances are exact integer ratios. A separate
counterfactual changes one response coefficient after the delivery.
"""

import json
from fractions import Fraction as F
from itertools import pairwise

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from . import lap_tapes, tap_address, tap_join, tap_records

FACE = 60
MARKS = (0, 4, 12, 16)
SCALE = 10**7


def prepare(links, c):
    lap = lap_tapes.ordered_lap(links, c[:, FACE])
    pos = lap.index(159)
    lap = lap[pos:] + lap[:pos]
    assert set(lap).isdisjoint({0, 146, 152})
    starts = {146: 1, 152: 1, 159: 1, 0: 5}
    stock = dict.fromkeys({x for pair in links for x in pair}, 0)
    stock.update(starts)
    assert sum(CHARGE_THIRDS[i] for i in stock.values()) == 0
    # Fluxes relative to the same divergence-paying parked preparation.
    change = np.zeros(len(links), dtype=int)
    parked = stock.copy()

    def move(u, v):
        i, j = sorted((u, v))
        idx = links.index((i, j))
        assert stock[u] and not stock[v]
        op = swap_term(stock[i], stock[j], int(change[idx]))
        assert op.amplitude == 1
        step = op.flux - int(change[idx])
        assert step == (1 if u > v else -1) * CHARGE_THIRDS[stock[u]]
        stock[i], stock[j], change[idx] = op.left, op.right, op.flux
        return idx, step

    for a, b in pairwise(lap + lap[:1]):
        move(a, b)
    assert stock == parked
    np.testing.assert_array_equal(change, c[:, FACE])
    route = [move(a, b) for a, b in pairwise(tap_join.ROUTE)]
    assert stock[153] == 5 and not stock[0]
    assert all(stock[i] == 1 for i in (146, 152, 159))
    for a, b in pairwise(tap_address.registration.GUIDE):
        assert not c[links.index(tuple(sorted((a, b))))].any()
    return lap, route


def priced(c, counts):
    # Sensitivity control only. Change k_f to 1.01 k_f in the
    # post-delivery generator. Keep the same initial electric words.
    step = tap_records.Field(c, counts)
    step.base *= 101
    step.rate *= 101
    step.rate[FACE] = step.rate[FACE] // 101 * 100
    return step


def snapshots(step, after, pilot, moves, sensors):
    e, r, b = step.zero()
    if pilot is not None:
        e += pilot
    current = e, r, b
    for transfer in moves:
        current = step.step(current, transfer)
    records = []
    for t in range(max(MARKS) + 1):
        if t:
            current = after.step(current)
        if t in MARKS:
            e, _, b = current
            records.append([F(int(e[i]), b) for i in sensors])
    return np.array(records, dtype=object).T


def rounded(x, scale=SCALE):
    return np.vectorize(lambda f: round(scale * f), otypes=[np.int64])(x)


def make():
    row, links, _, c, _ = tap_address.component(2)
    keys = tap_address.TAPS[2]
    sensors = [links.index(k) for k in keys]
    lap, route = prepare(links, c)
    old = json.loads(tap_join.INPUT.read_bytes())
    for key in ("manifest_sha256", "archive_sha256"):
        assert old["source"][key] == row[key]
    step = tap_records.Field(c, row["corners"])
    altered = priced(c, row["corners"])
    runs = {}
    for name, moves, after in (
        ("parked", [None] * len(route), step),
        ("delivered", route, step),
        ("control", route, altered),
    ):
        runs[name] = np.stack(
            [
                snapshots(step, after, pilot, moves, sensors)
                for pilot in (None, c[:, FACE])
            ]
        )
    p, s, _d = runs.values()
    for i, panel in enumerate(old["readings"]):
        assert panel["meter"] == sensors[i]
        tags = tap_join.end_records.NAMES[panel["home"]]
        observed = {4 * n: panel["marks"][str(key)] for key, n in tags.items()}
        np.testing.assert_array_equal(
            rounded(s[0, i], old["precision"]), [observed[t] for t in MARKS]
        )
    response = p[1] - p[0]
    np.testing.assert_array_equal(s[1] - s[0], response)
    assert np.all(s[0] != p[0]) and np.all(response != 0)
    receipts = {name: rounded(run) for name, run in runs.items()}

    def contrast(name):
        a, b = receipts[name]
        off, on = receipts["parked"]
        return (b - a) - (on - off)

    residual = contrast("delivered")
    changed = contrast("control")
    assert np.all(abs(residual) <= 2)
    assert not changed[:, 0].any() and np.all(abs(changed[:, 1:]) > 2)
    return {
        "scope": "2a and 2b. Simulated follow-ups. At each receiver subtract pilot off from on, then subtract the parked comparison. Guide exchanges after the delivery have zero projection on the two exterior contacts. A one percent higher price on one circuit after delivery is a changed generator for a sensitivity check only.",
        "source": old["source"],
        "links": keys,
        "lap": lap,
        "face": FACE,
        "field_writes_after_delivery": MARKS,
        "scale": SCALE,
        "four_mean_error_units": 2,
        "pilot_off_on": {name: v.tolist() for name, v in receipts.items()},
        "difference_units": residual.tolist(),
        "exact_difference": 0,
        "changed_generator_difference_units": changed.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
