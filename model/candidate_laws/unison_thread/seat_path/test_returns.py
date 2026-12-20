"""Check the arrival definition and both sides of the chronological split."""

import json

import numpy as np
from scipy.optimize import minimize_scalar

from ..reading_check import check_readings
from . import endpoints as e
from . import returns as r


def forward(words, slots):
    """Follow all distinguishable marks forward in a legal local order."""
    n = len(words)
    tags = [a if int(w[0]) // 27 != 1 else None for a, w in enumerate(words)]
    orders = slots.tolist()
    codes = words.tolist()
    next_slot = [0] * n
    ready = list(range(n))
    while ready:
        a = ready.pop()
        i = next_slot[a]
        if i == 3:
            continue
        b = orders[a][i]
        j = next_slot[b]
        if orders[b][j] != a:
            continue
        x, y, u, v = (codes[a][i] // d % 3 for d in (27, 9, 3, 1))
        assert 27 * y + 9 * x + 3 * v + u == codes[b][j]
        if x != 1 and y != 1:
            # Same sign or cancellation. No distinguished continuation.
            tags[a] = tags[b] = None
        elif x != u:
            tags[a], tags[b] = tags[b], tags[a]
        next_slot[a] += 1
        next_slot[b] += 1
        ready.extend([a, b])
    assert all(i == 3 for i in next_slot)
    return tags


def test_marked_arrivals_and_fixed_priorities():
    with np.load(e.stay.PACKET, allow_pickle=False) as archive:
        for key, data in e.archives():
            z = archive[key + "_closing"]
            counts, rows = r.opportunities(data, z)
            eligible = {(item["close"], item["launch"]): item for item in rows}
            assert sum(counts.values()) == len(data.rows)
            last = None
            for i, k, a, q, peers, neutral in e.trials(data):
                if k != last:
                    last = k
                    tags = forward(data.words[k], data.slots[k])
                assert tags[a] == r.backward(data.words[k], data.slots[k], a, q)
                if k == 0 or tags[a] in (None, a):
                    assert (k + 1, a) not in eligible
                    continue
                row = eligible[k + 1, a]
                assert tags[a] == row["origin"]
                # Reveal contact order solely to check the fixed-order forecast.
                order = data.slots[k + 1, a]
                split = sum(data.slots[k + 1, b, 0] == a for b in peers)
                rank = e.ORDERS.index(tuple(peers.index(int(b)) for b in order))
                support, P = e.gates(a, peers, neutral)
                truth = (
                    P[4 * rank + split, support.index(tags[a])]
                    if tags[a] in support
                    else 0.0
                )
                assert row["prob"]["observed_order"] == truth


def test_holdout_and_estimation():
    saved = json.loads((e.HERE / "returns.json").read_bytes())
    with np.load(e.stay.PACKET, allow_pickle=False) as archive:
        for key, data in e.archives():
            counts, all_rows = r.opportunities(data, archive[key + "_closing"])
            assert counts == saved[key]["selection"]
            for kind in ("primary", "strict"):
                rows = [x for x in all_rows if x["strict"] or kind == "primary"]
                table = r.table(rows)
                check_readings(table, saved[key][kind])
                train = [x for x in rows if x["close"] <= 32]
                held = [x for x in rows if x["close"] > 32]
                # No later return changes the trained parameter.
                training_only = r.table(train)
                for field in r.FIELDS:
                    model = table[field]
                    assert model["train_factor"] == training_only[field]["train_factor"]

                    def score(items, w):
                        p = np.array([x["prob"][field] for x in items])
                        y = np.array([x["origin"] == x["end"] for x in items])
                        q = p * w / (1 - p + p * w)
                        return np.log(
                            np.where(y, q, 1 - q) / np.where(y, p, 1 - p)
                        ).sum()

                    opt = minimize_scalar(
                        lambda w: -score(train, w),
                        bounds=(0.125, 1.0),
                        method="bounded",
                        options={"xatol": 1e-12},
                    )
                    assert abs(opt.x - model["train_factor"]) < 1e-6
                    for name, w in (
                        ("held_gain", model["train_factor"]),
                        ("held_half", 0.5),
                    ):
                        np.testing.assert_allclose(
                            model[name], score(held, w), atol=1e-10, rtol=0
                        )
                    assert abs(model["held_gain"]) < r.LIMIT
