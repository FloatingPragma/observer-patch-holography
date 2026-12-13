"""Check the terminal meter, direct load comparison and the strict source."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.observer_clock import change
from ...runner import check
from . import neutral


def test_return_effect():
    # Propagate both endpoint orders together. Check the off-diagonal terms of
    # the effect as well as the return rates for the two sharp orders.
    s = Sector(((6, 8), (7, 6)), {6: 5, 7: 0, 8: 4}, (0, 0))
    hit = np.array([w[0] == 5 for w in s.words])
    vectors = np.eye(6)[:, hit]
    swap = np.eye(2)[::-1]
    m = neutral.meter([7, 6, 8])
    pulses = [expm(-1j * s._generator((i,))) for i in range(2)]
    for n in range(m["waits"][-1] + 1):
        if n in m["waits"]:
            j = m["waits"].index(n)
            even, odd = m["VV"][j], m["UV_odd"][j]
            actual = vectors[hit].conj().T @ vectors[hit]
            expected = ((even + odd) * np.eye(2) + (even - odd) * swap) / 2
            np.testing.assert_allclose(actual, expected, atol=neutral.TOL, rtol=0)
        vectors = pulses[n % 2] @ vectors


def test_charge_reader_and_terminal_load():
    r = neutral.read()
    check(r, json.loads(Path(neutral.__file__).with_suffix(".json").read_bytes()))
    previous = json.loads(Path(change.__file__).with_suffix(".json").read_bytes())
    assert previous["manifest_sha256"] == r["manifest_sha256"]
    assert len(r["layouts"]) == 2
    for layout in r["layouts"]:
        assert layout["routes"]["trials"] == 5040
        for row in layout["records"]:
            rates = [a["return_with_vacancy"] for a in row["arms"]]
            assert min(np.diff(rates)) > 0.206
            assert (
                np.ptp([a["return_with_internal_neutrals"] for a in row["arms"]])
                < neutral.TOL
            )
            for arm in row["arms"]:
                u = arm["uppers"]
                np.testing.assert_allclose(
                    arm["load_one_and_neutral"],
                    u * np.array(row["pick"]),
                    rtol=0,
                    atol=neutral.TOL,
                )
                assert abs(sum(arm["sharp_load"]) - 8 - u) < neutral.TOL
            if row["count"] == 1:
                # The strict companion had no class mark in either trial.
                assert (
                    abs(
                        row["arms"][2]["load_one_and_neutral"][9]
                        - previous["strict_no_meter_N_P"][0]
                    )
                    < neutral.TOL
                )
