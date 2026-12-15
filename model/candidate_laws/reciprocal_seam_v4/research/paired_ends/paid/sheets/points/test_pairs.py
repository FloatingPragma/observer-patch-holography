"""Check sequential booking by exterior products and the accepted plane comparison."""

import numpy as np
import pytest

from ...read import Unresolved, intersects
from .. import bench, turns
from ..turns import source
from . import emitter, pairs, reader as r
from .__main__ import cases


def test_pair_and_control_fits(panels):
    for name, array, change in cases():
        if name in ("flip", "ladder"):
            continue
        for bank, side in (("L", 1), ("R", -1)):
            single = panels[name][bank]
            panel = pairs.panel(array, change, side, single["data"])
            table = panel["records"]
            out = panel["report"]
            assert out["erased"] == "No resolved exchange fraction"
            assert out["price"] and out["spin_pass"] and all(map(all, out["checks"].values()))
            assert intersects(out["rest"], single["report"]["rest"], single["report"]["parity"])
            assert np.ptp(out["rest"]) < .0009
            assert intersects(out["fee"], [side*array.fee]*2)
            assert intersects(out["same"]+out["displaced"], [1.5, 1.5])
            assert out["same"][1] < .75 < out["displaced"][0]
            assert table["spin"][0]["joint"] < 1e-32
            assert 0 < table["rest"][0]["joint"] < 1e-20
            for rows in table.values():
                for row in rows:
                    assert 0 <= row["joint"] <= row["independent"] < 1e-19
                    assert row["first"] < 3e-10
            # The exchange inversion gets only two single-point prices.
            minimal = {key: [table[key][0]] for key in ("one", "three")}
            found, _ = r.peaks(single["data"])
            work = [r.line(found, key).work for key in (r.X, r.XXX)]
            fit = pairs.fit(minimal, *work)
            np.testing.assert_array_equal(fit["rest"], out["rest"])
            for values in minimal.values():
                values[0] = dict(values[0], joint=values[0]["independent"])
            with pytest.raises(Unresolved):
                pairs.fit(minimal, *work)


@pytest.mark.parametrize("side", (1, -1))
def test_wedge_on_all_seats_and_transfer_to_the_plane_reader(side):
    array = bench.Array()
    modes = emitter.modes(array)
    for position in (0, 1, 2):
        price = np.unique(modes.energy)[position]+side*array.fee
        gate = pairs.projected(modes, array, side, price, "common")
        offset = (512, 0, side*array.separation)
        a = pairs.local(gate, (0, 0, 0))
        b = pairs.local(gate, offset)
        # Direct 2 by 2 minors for every pair of incoming seats.
        joint = 0.
        for i in range(len(a)):
            for j in range(i):
                crossed = np.outer(a[i], b[j])-np.outer(a[j], b[i])
                joint += np.sum(abs(crossed)**2)
        assert pairs.grants(gate, offset)["joint"] == pytest.approx(joint, abs=1e-32)
        if position == 0:
            rest = gate[1]
    # A local accepted seat, averaged after selection, gives the same
    # mixture on the rest doublet as the coherent source in the turn test.
    density = rest.conj().T @ rest
    density /= density.trace()
    w = source.profile(8)
    seat = np.kron((np.r_[w, side*w[::-1]]/np.sqrt(2))[:, None], np.eye(2))
    tap = seat @ seat.conj().T
    scores = []
    for hold, first, second in turns.SCHEDULE:
        pulses = source.turns(hold, "common")
        a = source.circuit(pulses, first, np.eye(32, dtype=complex))[0]
        b = source.circuit(pulses, second, np.eye(32, dtype=complex))[0]
        scores.append(np.trace(tap @ b @ density @ a.conj().T).real/(2*array.period))
    expected = source.compare(array, side)[1]
    np.testing.assert_allclose(scores, expected, rtol=0, atol=1e-14)
    assert scores[-1] < 0 < scores[-2]
