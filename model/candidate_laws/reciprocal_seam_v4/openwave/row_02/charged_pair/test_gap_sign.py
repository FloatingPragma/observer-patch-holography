"""Check the charge-to-fork implication on coherent inputs and all three seats."""

import json
from math import hypot, pi
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import gap_sign as m
from .formation_meter import signs

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_complete_reading():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for row in DATA["panels"]:
        d = (2*row["field"]+3)/72
        delta = 2*(hypot(pi/4, d)-pi/4)
        for key, value in (("even_gap", delta), ("odd_gap", delta+pi/2)):
            lo, hi = row[key]
            assert lo < value < hi
        reference = row["rows"][0]["charge"]
        for trial, sign in zip(row["rows"], (1, -1, 0, 0, .5, .5), strict=True):
            assert abs(trial["predicted"]-sign) < 2e-8
            assert abs(trial["observed"]-sign) < 1.31e-7
            assert max(abs(np.subtract(reference, trial["neutral_off"]))) < 2e-10
        assert max(abs(np.subtract(reference, row["rows"][1]["charge"]))) > .2


def test_clock_as_operator_on_neutral_seats():
    links = m.fork.m.waves.wiring(False)
    for f in m.gap.FIELDS:
        s = m.fork.with_upper(m.fork.prepare(links, f, -3-f), f)
        # Present all three sharp positions before the B-E transposition.
        basis = np.stack([s.launch(), m.route(s, s.launch(), (0, 1, 0)),
                          m.route(s, s.launch(), m.SWAP_BE)], axis=1)
        swap = np.eye(3)[[1, 0, 2]]
        start = m.route(s, basis, m.SWAP_BE)
        assert np.array_equal(start[s.swaps[3]], start @ swap)
        contact, step, _ = m.instrument(s)
        off = m.instrument(s, False)[1]
        launched = contact @ start
        tagged = np.array([w[s.owners.index(m.fork.A)] == 5 for w in s.words])
        for n in (0, 1, 2, 3, 5, 39, 512):
            v = np.linalg.matrix_power(step, n) @ launched
            # Reconstruct the full sesquilinear effect of the four pulses.
            effects = []
            for z in (1, -1, -1j, 1j):
                out = contact[tagged] @ (v*np.where(tagged, z, 1)[:, None])
                effects.append(out.conj().T @ out)
            a, b, x, y = effects
            z = (a-b)+1j*(x-y)
            even = (np.eye(3)+swap)/2
            odd = (np.eye(3)-swap)/2
            np.testing.assert_allclose(z, z[2, 2]*(even+1j**n*odd), atol=2e-12, rtol=0.)
            # Turning off exchange between neutrals cannot change the path
            # after transfer. It rotates only the packed reference.
            moved = np.array([w[s.owners.index(m.fork.D)] != 5 or
                              w[s.owners.index(m.fork.C)] != 5 for w in s.words])
            assert np.max(abs(v[moved]-(np.linalg.matrix_power(off, n) @ launched)[moved])) < 2e-12


def test_missing_or_unmatched_clock():
    with pytest.raises(ValueError, match="Missing"):
        m.from_charge([[.5]*4])
    even = DATA["panels"][0]["rows"][0]["charge"]
    with pytest.raises(ValueError, match="fails"):
        m.from_charge([even, [.5]*4])
