"""One-address return, independent energy balance and deliberate omissions."""

import numpy as np
import pytest
from scipy.linalg import expm

from ..internal_charge.tree import Tree
from . import banks, local, meter, work
from .guide import Guide


@pytest.mark.parametrize("signed", (True, False))
def test_local_source_sees_the_rest_line_after_background_subtraction(signed):
    s = Guide(Tree(spacing=7), signed=signed)
    d, _ = banks.survey(s)
    sample = local.sample(s)
    for odd, name in enumerate(("plus", "minus")):
        settings = sample["window"]
        p = local.returns(s, site=17, odd=odd, empty=True, **settings)
        rates = np.array(sample[name]["rates"])
        np.testing.assert_allclose(p[:, 1]-p[:, 0], rates[:, 1]-rates[:, 0],
                                   atol=1e-10, rtol=0)
        assert np.count_nonzero(p[:, 0]) == 0
        assert np.all(rates[:, 0] > 1e-10)
        for key in ("ideal", "sampled"):
            lo, hi = sample[name][key]["energy"]
            assert lo < (-d if odd else d) < hi and lo*hi > 0
        null = local.returns(Guide(s.tree, signed=signed, same=True), empty=True, **settings)
        lo, hi = local.read(null, 1e-10, **settings, band=sample["band"])["energy"]
        assert lo < 0 < hi
        with pytest.raises(ValueError):
            local.read(np.zeros_like(rates), 1e-10)
    with pytest.raises(ValueError, match="matched"):
        local.returns(Guide(Tree(), signed=signed))


@pytest.mark.parametrize("signed", (True, False))
def test_all_occupations_and_switch_work_on_every_dial(signed):
    s = Guide(Tree(spacing=7), signed=signed)
    d, _ = banks.survey(s)
    runs = {k: meter.Contact(s, k == "hole", site=17).scan() for k in ("extra", "hole")}
    sample = work.sample(runs)
    for key, run in runs.items():
        peak = run["peak"]
        assert peak["success"] > .99
        assert abs(peak["success"]-run["reverse"]["success"]) < 1e-9
        assert abs(peak["switch"]) > 1e-6
        for row in [*run["points"], run["reverse"]]:
            assert 0 <= row["success"] <= row["transfer"]+1e-10 <= 1+1e-9
            assert abs(sum(row["work"].values())-row["switch"]) < 1e-9
            if row["flags"] is not None and row["transfer"] > .1:
                records = np.array([.5, *row["flags"]])
                bounds = np.clip(np.column_stack([records-1e-10, records+1e-10]), 0, 1)
                a, b = work.infer(bounds)
                assert a <= d <= b
        for how in ("ideal", "sampled"):
            low, high = sample["records"][key][how]
            assert low < d < high and high/low < 1.4
        # The coarser dial alone, with switch and spectator costs dropped,
        # misses the actual input energy on both branches.
        coarse = run["points"][run["coarse"]]
        assert abs(coarse["calibration"]-d) > 1e-4
        data = np.repeat(np.array([.5, *coarse["flags"]])[:, None], 2, axis=1)
        data[4] = data[5]
        wrong = work.infer(data)
        assert not wrong[0] <= d <= wrong[1]
        data[-1] = 1.
        with pytest.raises(ValueError):
            work.infer(data)
    with pytest.raises(ValueError, match="matched"):
        meter.Contact(Guide(Tree(), signed=signed))


def test_direct_transfer_against_independent_propagator():
    s = Guide(Tree(spacing=7), signed=True)
    c = meter.Contact(s)
    # Rebuild the joint operator from neutral sign prices and one selected port.
    h = np.pad(s.h.toarray(), ((0, 1), (0, 1)))
    h[0, -1] = h[-1, 0] = np.pi/1024
    h[-1, -1] = 7/12+7*np.pi/4+np.pi*(1-np.cos(33*np.pi/512))/2
    v = expm(-4096j*h) @ c.initial
    p = abs(np.linalg.det(c.target.conj().T @ v))**2
    assert abs(p-c.transfer(33)["success"]) < 1e-9
