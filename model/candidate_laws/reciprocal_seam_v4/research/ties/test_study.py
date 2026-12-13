"""Direct checks of tie supports, indispensable records and the order control."""

from itertools import product
import json

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q
from ...runner import check
from ...delivery import detect, parent, strengths
from ...cell import probe_blades
from ....reciprocal_seam.coupled.electric_audit import operator_state_tables
from . import cone
from .study import LOADS, RECEIPT, alternatives, report, tie


def test_native_sign_reversal_is_the_swap_exactly_on_the_ties():
    swap = np.array([[0, 1], [1, 0]])
    count = 0
    for x, y in product(range(7), repeat=2):
        if abs(LOADS[x] - LOADS[y]) != 1:
            assert alternatives(x, y, 2, "quiet") == alternatives(x, y, 2, "coherent")
            continue
        count += 1
        for f in (-3, 0, 2, 3):
            records, w, r, u = tie(x, y, f)
            assert len(set(records)) == 4
            assert np.array_equal(r @ w, w @ swap)
            np.testing.assert_allclose(w.T @ w, np.eye(2), atol=1e-14)
            np.testing.assert_allclose(u @ u, swap, atol=1e-14)
            np.testing.assert_allclose(abs(u) ** 2, 0.5, atol=1e-14)
            for a, b, k, mark, z in alternatives(x, y, f, "coherent"):
                assert Q[a] - k == Q[x] - f and Q[b] + k == Q[y] + f
                assert mark is None and np.isclose(abs(z) ** 2, 0.5)
    assert count == 20


def test_vacancy_transfer_books_the_same_five_code():
    # The two-visit amplitude is identical including the paid link, so
    # after calibration it gives the same booked chart on every label.
    arrivals = []
    for x in range(1, 6):
        u = tie(x, 0, 0)[-1]
        arrivals.append((u @ u)[1, 0])
    charts, trials = operator_state_tables()
    c = charts[30]
    raw = trials @ c
    blades = np.asarray([np.asarray(b, complex) for _, b in probe_blades()])
    p = np.stack(
        [detect(t, np.array(arrivals), blades) for t in (raw, c.conj().T @ raw)],
        axis=-1,
    )
    np.testing.assert_allclose(p, parent()[30], rtol=0, atol=1e-13)
    assert strengths(p)["rank"] == [9, 10, 12]


def test_terminal_alternatives_and_five_visit_cone():
    r = report()
    check(r, json.loads(RECEIPT.read_text()))
    assert r["neutral_arrival_16"] == dict(
        quiet=[0, 0, 0],
        record=[0, 0.5, 0.5],
        coherent=[0, 0.5, 1],
        one_factor=[0, 0.5, 1],
    )
    assert r["one_pass"]["coherent"] == r["one_pass"]["record"]
    for mode, events in r["one_pass"].items():
        strict = sum(e["probability"] for e in events if e["strict_at_B"])
        assert strict == (0.25 if mode in ("coherent", "record") else 0)
    for b, colour in product((None, 0, 4, 5), (1, 2, 3)):
        rows = cone.run(alternatives, "coherent", b, colour)
        assert sum(t["probability"] for t in rows if t["strict_at_B"]) == 0.25
        assert (
            sum(t["probability"] for t in rows if t["stocks_12_16_0"] == [colour, 4, 5])
            == 0.125
        )
        assert sum(
            t["probability"] for t in rows if t["stocks_12_16_0"][2] == colour
        ) == (0.125 if b in (None, 5) else 0.0)
        assert (
            sum(t["probability"] for t in rows if t["stocks_12_16_0"][0] == colour)
            == 0.5
        )
    assert (
        sum(
            t["probability"]
            for t in r["funded_AB"]["0"]
            if 6 not in t["stocks_12_16_0"]
        )
        == 0.5
    )
    assert all(6 in t["stocks_12_16_0"] for t in r["reverse_funded_0"])
