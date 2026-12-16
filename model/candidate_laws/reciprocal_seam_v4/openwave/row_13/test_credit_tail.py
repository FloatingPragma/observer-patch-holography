"""Independent checks of the extreme price reading and its reachability."""

from collections import Counter
import json

import numpy as np

from . import cluster_guard
from . import credit_tail as c


def test_unique_charge_history_with_both_colour_orders():
    _, times, _ = c.work_order.chart()
    # Keep distinct positive names. Count every history, including both
    # permutations at an occupied meeting. No projection during flight.
    histories = Counter({(220, 221, 222): 1})
    for t in range(8):
        for edge in np.flatnonzero(times[214:225] == t % 7) + 214:
            for word, count in list(histories.items()):
                if edge in word or edge + 1 in word:
                    swapped = tuple(
                        2 * edge + 1 - j if edge <= j <= edge + 1 else j for j in word
                    )
                    histories[swapped] += count
    assert np.flatnonzero(times[216:223] == 1).tolist() == [0, 3, 5]
    hits = {
        w: count
        for w, count in histories.items()
        if w[1] in (216, 217)
        and sorted(j // 2 for j in (w[0] - 219, w[2] - 219)) == [0, 1]
    }
    # The B2 positive pair may exchange. Both alternatives give one
    # charge history. That turn is unitary on the unresolved colours.
    assert hits == {(220, 217, 222): 1, (222, 217, 220): 1}

    def price(places):
        charges = np.zeros(445, int)
        charges[np.array(places) - 4] = (1, -3, 1)
        return sum((np.cumsum(charges) - 3) ** 2)

    assert price((220, 221, 222)) == 5605
    assert price((220, 217, 222)) == 5707
    assert [
        price(w) - 5707 for w in ((220, 216, 222), (219, 217, 222), (220, 217, 221))
    ] == [27, -11, -9]


def test_exact_tail_and_unprobed_rates():
    old = json.loads(c.OUT.read_bytes())
    replay = c.report()
    for key in ("manifest", "holders", "floor_billionths"):
        assert replay[key] == old[key]
    proof = replay["floor_billionths"]
    assert proof["peak_rungs"] == 615802995301
    assert proof["peak_probability"] == 1801274
    rates = replay["even_odd"]
    for key, values in rates.items():
        np.testing.assert_allclose(values, old["even_odd"][key], rtol=0, atol=2e-9)
    np.testing.assert_allclose(
        rates["B2_over_pi"],
        np.array(cluster_guard.second_price()) / 1e9,
        rtol=0,
        atol=1e-9,
    )
    np.testing.assert_allclose(
        rates["B9_over_615_rungs"], proof["peak_probability"] / 1e9, rtol=0, atol=1e-9
    )
    assert min(rates["B9_over_pi_plus_13_rungs"]) > 0.0623
