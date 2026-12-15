"""Check the donor exchange algebra on every word and both pulse orders."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ....runner import check
from . import charge_order, donor_turn as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_complete_exchange_algebra():
    # Build T by permuting the actual neutral positions without any path routing.
    sector = m.booking([-1, -2]*5)
    rows, raw, flag, z = m.routes(sector)
    words = [sector.words[i] for i in rows]
    lookup = {w: i for i, w in enumerate(words)}
    total = np.zeros_like(flag)
    for i, word in enumerate(words):
        for a, b in combinations([j for j in range(1, 9) if word[j] != 5], 2):
            new = list(word)
            new[a], new[b] = new[b], new[a]
            total[lookup[tuple(new)], i] += 1
    eye = np.eye(560, dtype=int)
    np.testing.assert_array_equal(raw, flag+3*eye)
    np.testing.assert_array_equal(flag, flag.T)
    np.testing.assert_array_equal(flag*z, -z[:, None]*flag)
    np.testing.assert_array_equal(flag@flag, total-5*eye)
    # A pulse before or after a release gives the same accepted operation.
    for j in range(1, 8):
        move = np.searchsorted(rows, sector.swaps[j, rows])
        np.testing.assert_array_equal(flag[:, move], flag[move])
        np.testing.assert_array_equal(z[move], z)
    charge = np.argmax(np.array(words)[:, 1:] == 5, axis=1)
    np.testing.assert_array_equal(charge[:, None]*flag, charge*flag)
    for name in ("adjacent", "across"):
        v = m.source(sector, name)[rows]
        assert abs(np.linalg.norm(v)-1) < 1e-12
        np.testing.assert_allclose(flag@v, -v, rtol=0, atol=1e-12)
    _, idle, transfer, _ = m.routes(sector, False)
    np.testing.assert_array_equal(idle, 7*eye)
    assert not transfer.any()


def test_both_interference_ports_and_misses():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for panel in DATA["panels"]:
        charge = np.asarray(panel["charge"])
        np.testing.assert_allclose(charge.sum(axis=1), 1, atol=1e-10, rtol=0)
        assert np.min(charge) > .01
        for key, even, odd in [("all_returns", 9, [1, 1, 4]),
                               ("changed_donor", 0, [1, 1, 4]),
                               ("parked", 49, [0, 0, 0]), ("parked_change", 0, [0, 0, 0])]:
            result = panel[key]
            np.testing.assert_allclose(result["bright"], charge*even/64, atol=1e-10, rtol=0)
            if key == "changed_donor":
                assert result["dark"] == panel["all_returns"]["dark"]
            np.testing.assert_allclose(result["dark"][:2], charge[:2]*odd[0]/64, atol=1e-10, rtol=0)
            np.testing.assert_allclose(np.sum(result["dark"], axis=1), np.array(odd)/64,
                                       atol=1e-10, rtol=0)
            np.testing.assert_allclose(result["missed"], 1-(even+np.array(odd))/64,
                                       atol=1e-10, rtol=0)


def test_mobile_reference_independent_decomposition_and_first_arrival():
    assert DATA["joined"] == [[7, 5, 0, 3], [6, 1, 4], [2]]
    for panel in DATA["panels"]:
        f = panel["field"]
        record = panel["released"]
        z = np.hstack([charge_order.reduced_spectrum(k, f, DATA["joined"])[0] for k in range(5)])
        assert len(z) == 630
        gap = (abs(z[:, None]-z)+np.eye(630)).min()
        assert abs(gap-record["minimum_chord"]) < 1e-10
        assert gap > 8e-7
        w = np.hypot(np.pi/4, (2*f+3)/72)
        p = (np.pi/4*np.sin(w)/w)**2
        np.testing.assert_allclose(record["lower_at_donor"][0], p*np.array(panel["charge"])[:, 0],
                                   atol=1e-10, rtol=0)
