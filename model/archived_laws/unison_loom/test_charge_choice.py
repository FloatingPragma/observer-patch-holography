"""Cross-check the other receiver's load journal on every Loom booking."""
import numpy as np
import pytest

from ..unison import charge_modes as cm
from ..unison.candidate import appointments
from . import charge_choice as cc


def test_each_delivery():
    result = cc.campaign()
    for key, row in result["records"].items():
        info, tape, _, receipts = cc.receive(cc.HERE/"records"/key)
        assert row["active"] == receipts[-1]["active_sha256"]
        assert row["receivers"] == [0, len(info["faces"])-1]
        _, order, ind, *_ = appointments(info)
        loads = np.array(info["initial_loads"])
        counts = {k:np.zeros(2, int) for k in row["counts"]}
        # Replay the two calendars, reading the higher endpoint first.
        for t, (lo, hi) in enumerate(zip(tape["lo"], tape["hi"], strict=True)):
            lone = {k for k in (0, 2) if np.count_nonzero(loads == k) == 1}
            for (i, j), e in zip(order, ind, strict=True):
                x, y = loads[j], loads[i]
                swap = (y-x)*(hi[e]-lo[e]) > 0
                if x+y in (1, 3):
                    keys = ["all", "vacancy" if x+y == 1 else "double"]
                    if x in lone or y in lone:
                        keys.append("unique")
                    for label, meter in (("opening", lo[e]+hi[e]),
                                         ("previous", tape["close"][t-1,e] if t else 0)):
                        if meter != 0:
                            keys.append(label+("_decrease" if (x-y)*meter < 0 else "_increase"))
                    for name in keys:
                        counts[name] += [1, int(swap)]
                    if swap:
                        loads[j], loads[i] = y, x
                elif x != y:
                    loads[j] = loads[i] = 1
        np.testing.assert_array_equal(loads, info["final_loads"])
        assert {k:v.tolist() for k,v in counts.items()} == row["counts"]
    assert result["pooled"]["all"]["swaps"] == 6307
    assert result["pooled"]["all"]["choices"] == 12527
    assert result["pooled"]["unique"]["choices"] == 707
    lo, hi = result["pooled"]["all"]["interval"]
    assert .486 < lo < .487 and .520 < hi < .521


def test_counterfeit_partner_order():
    info, tape, *_ = cc.receive(cc.HERE/"records"/"L1-6092")
    info["partners"][0] = [info["partners"][0][0]]*3
    with pytest.raises(ValueError, match="distinct"):
        cm.tally(info, tape)
