"""Independent contact sweep, hand tracking and checks of the finite inequalities."""

from decimal import Decimal
from itertools import combinations
import json

import numpy as np
import pytest

from ..radial.queue_check import advance
from . import read as r


def reference_bounds(lab):
    """Follow mutually exposed appointments in reverse queue order."""
    T, n, _ = lab.shape
    result = np.empty((T, n, 2), int)
    for reverse in (False, True):
        state = [-T - 1 if reverse else 0] * n
        for t in range(T, 0, -1) if reverse else range(1, T + 1):
            state[0] = -t if reverse else t
            result[t - 1, :, int(reverse)] = np.negative(state) if reverse else state
            if reverse and t > 1:
                advance(lab[t - 1, :, ::-1].tolist(), state, state.copy())
            if not reverse and t < T:
                advance(lab[t].tolist(), state, state.copy())
    return result


def release_pass(h, lab, stop):
    """Take every appointment once and exchange hand labels across odd splits."""
    T, n, _ = lab.shape
    code = r.sphere._codes(h).reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    loads = np.asarray(h["initial_loads"], int)
    hand = list(range(n))
    opened = set(np.flatnonzero(loads != 1).tolist())
    active = opened.copy()
    unresolved = set()
    hops = {a: [] for a in opened}
    route = {a: [] for a in opened}
    released = {}
    edges, orders = r.links(h, lab)
    for t, groups in enumerate(orders[:stop], 1):
        changed = [False] * n
        slots = [0] * n
        cancellations = set()
        for group in groups:
            for k in group:
                i, j = map(int, edges[k])
                assert lab[t - 1, i, slots[i]] == j and lab[t - 1, j, slots[j]] == i
                w, z = code[t - 1, i, slots[i]], code[t - 1, j, slots[j]]
                slots[i] += 1
                slots[j] += 1
                a, b = int(w // 27), int(z // 27)
                x, y = int(w // 3 % 3), int(z // 3 % 3)
                if a == b and a != 1:
                    unresolved.update([hand[i], hand[j]])
                if abs(a - b) == 2:
                    cancellations.update([hand[i], hand[j]])
                if x != a:
                    changed[i] = changed[j] = True
                    if (a + b) % 2:
                        hops[hand[i if a != 1 else j]].append(t)
                        hand[i], hand[j] = hand[j], hand[i]
                assert sorted((x, y)) == [(a + b) // 2, (a + b + 1) // 2]
        assert min(slots) == max(slots) == 3
        for j, tag in enumerate(hand):
            if tag not in active:
                continue
            q = int(loads[tag] - 1)
            if tag in cancellations:
                assert code[t - 1, j, -1] // 3 % 3 == 1 and changed[j]
                active.remove(tag)
                live_moves = [u for u in hops[tag] if u < t]
                released[tag] = dict(
                    origin=tag,
                    q=q,
                    t=t,
                    j=j,
                    closes=route[tag],
                    hops=live_moves,
                    moving=sorted(set(live_moves)),
                )
            else:
                assert code[t - 1, j, -1] // 3 % 3 == loads[tag]
                route[tag].append(j)
    keep = [
        released[i]
        for i in sorted(released.keys() - unresolved)
        if len(released[i]["moving"]) >= 2
    ]
    return dict(
        no_release=len(active),
        ambiguous=len(unresolved & released.keys()),
        few=len(released.keys() - unresolved) - len(keep),
        kept=len(keep),
    ), keep


def check_bounds(rows, limits, bounds):
    values = dict(mixed=[], waiting=[], moving=[])
    for row in rows:
        for i, j in combinations(range(1, row["t"]), 2):
            a, b = row["closes"][i - 1], row["closes"][j - 1]
            pp, ff = [int(t) for t in limits[i - 1, a]]
            p, f = [int(t) for t in limits[j - 1, b]]
            if min(pp, p) < 1 or max(ff, f) > 97:
                continue
            count = len(set(range(i + 1, j + 1)) & set(row["hops"]))
            wait = j - i - count
            product = (p - pp + 1) * (f - ff + 1)
            if count:
                cap = (Decimal(product).sqrt() - wait) / count
                group = "mixed" if wait else "moving"
            else:
                cap = Decimal(product).sqrt() / wait
                group = "waiting"
            values[group].append((cap, row["origin"], i, j, product < (j - i) ** 2))
    for name, actual in values.items():
        row = bounds[name]
        assert row["count"] == len(actual)
        assert row["unit_conflicts"] == sum(v[-1] for v in actual)
        assert row["origins"] == len(set(v[1] for v in actual))
        best = min(actual)[0]
        assert row["lower"] <= best * row["scale"] < row["upper"]
        witnesses = {(x["origin"], x["start"][0], x["end"][0]) for x in row["limiting"]}
        assert witnesses == {v[1:4] for v in actual if v[0] == best}


@pytest.mark.parametrize("key", r.PINS)
def test_read(key):
    report = r.read(key)
    assert report == json.loads((r.HERE / "results.json").read_bytes())[key]
    h, lab, stop = r.packet(key)
    counts, rows = release_pass(h, lab, stop)
    assert counts == report["counts"] and counts["kept"] == 48
    assert rows == report["cohort"]
    limits = reference_bounds(lab)
    np.testing.assert_array_equal(limits, r.brackets(h, lab)[1:])
    check_bounds(rows, limits, report["bounds"])
    reduced = report["envelope"]
    complete = list(r.spans(rows, r.brackets(h, lab)))
    assert all(x in complete for x in reduced)
    for v in complete:
        assert any(
            all(x[k] ** 2 * v["B"] >= v[k] ** 2 * x["B"] for k in ("moves", "waits"))
            for x in reduced
        )


def test_witness_precision():
    reports = json.loads((r.HERE / "results.json").read_bytes())
    for k, tag, release in (("1963001", 271, (9, 262)), ("1973001", 1194, (23, 541))):
        (item,) = [a for a in reports[k]["cohort"] if a["origin"] == tag]
        assert (item["t"], item["j"]) == release
        (x,) = reports[k]["bounds"]["moving"]["limiting"]
        i, _, p, f = x["start"]
        j, _, P, F = x["end"]
        assert tag == x["origin"] and j - i == x["moves"] == 2
        assert (1 + P - p) * (1 + F - f) == x["B"] == (2 if tag == 271 else 1)
        # Extra half-tick on each side of each endpoint bin removes this
        # individual conflict. This does not certify a joint geometry.
        assert (2 + P - p) * (2 + F - f) >= 4
    (w,) = reports["1963001"]["bounds"]["waiting"]["limiting"]
    assert w["origin"] == 969 and w["waits"] == 2 and w["B"] == 2
