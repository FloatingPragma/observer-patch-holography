"""Cross-check changes of storage independently of the charging clock."""

from collections import Counter
import math

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_reference as f


def test_same_charge_and_three_stores():
    w, field, remote = f.prepared()
    original, old = f.op.blank()
    assert len(set(remote)) == 60 and Counter(original.values()) == Counter(w.values())
    assert old == field
    for p, _, d in f.op.arms.copies():
        assert [w[i] for i in d] == [5, 0, 0]
        assert all(w[i] == 0 for i in p)
    with pytest.raises(ValueError):
        f.records(0, 4)
    for length in (1, 2, 3):
        data = f.beat(0, length)
        # Exact node forces W = J/2 - length/4 and leaves weight 1/5.
        rate = (2-length)/12
        z = np.exp(1j*(length**2/12-rate*(6*f.op.CHECKS+f.sharp.DELAYS)))/5
        a, b = (data[..., 0]-data[..., 1]).T
        np.testing.assert_allclose(z, a+1j*b, atol=1e-9, rtol=0)
        np.testing.assert_allclose(data[..., 2], .4, atol=1e-9, rtol=0)


def test_scales_and_external_inputs_do_not_set_the_frequencies(monkeypatch):
    result = f.readout()
    for record in result["readings"]:
        lo, hi = record["phase"]
        assert lo < (2-record["length"])/12 < hi
        a, b = record["corrected_phase"]
        assert a < 1/6 < b
    direct = result["direct_clock"]
    assert direct["target_phase"] == pytest.approx(4.18546e-23, rel=1e-5, abs=0)
    assert 1.99e21 < min(direct["ratio"]) < max(direct["ratio"]) < 2e21
    assert min(direct["mass_kg"]) < float(f.PLANCK)/12 < max(direct["mass_kg"])
    monkeypatch.setattr(f, "ELECTRON", 2*f.ELECTRON)
    changed = f.readout()
    assert changed["readings"] == result["readings"]
    assert changed["direct_clock"]["target_phase"] == 2*direct["target_phase"]


def test_no_hidden_whole_turn_in_the_short_route():
    # Use an independently extracted per-record reading from each receiver.
    from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_scale

    shaped = frame_scale.recover(np.array(frame_scale.run()["counts"]["single"]))
    sharp = f.sharp.frequency(np.array(f.sharp.readout()["records"]["first"]))
    for lo, hi in (shaped, sharp):
        assert 1/36 < lo < 1/12 < hi < math.pi
        assert float(f.ELECTRON/f.PLANCK) < min(lo, 2*math.pi-hi)/1e21
