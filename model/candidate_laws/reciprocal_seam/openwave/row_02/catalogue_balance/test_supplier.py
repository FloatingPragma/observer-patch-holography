"""Independent cut reconstruction, with the unwanted sign retained as a control."""
from fractions import Fraction as F
import json

from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance import listeners as l

RECEIPT = json.loads((l.HERE/"supplier.json").read_text())


def test_both_orders():
    assert RECEIPT["manifest_sha256"] == l.MANIFEST
    assert RECEIPT["sites"] == [1553752664, 1553752688, 1553752667, 1553752665]
    assert RECEIPT["engine"] == json.loads((l.HERE/"listeners.json").read_text())["engine"]
    assert [x["acquired"] for x in RECEIPT["clocks"]] == [True, False, False]
    assert [x["exposure"] for x in RECEIPT["clocks"]] == [[98, 182], [65535]*2, [65535]*2]
    cases = RECEIPT["cases"]
    assert sorted((c["wait"], c["atH"]) for c in cases) == [(0,4),(0,5),(1,4),(1,5)]
    for case in cases:
        matched = case["atH"] == 4
        assert case["atA"] == (5 if matched else 4)
        assert case["probability"] == 0.5
        assert case["same"] == [matched, matched, matched or not case["wait"]]
        for name in ["early", "late"]:
            r = case[name]
            delay = name == "late"
            assert r["held"] == ([0,0,6,0] if delay else [0,case["atH"],case["atA"],0])
            assert r["guard"] == ("split" if delay else "quiet")
            assert r["probeThirds"] == (None if delay else 3 if matched else 0)
            # Recover transfer signs from the two charged cuts. At the wait
            # there is one negative charge, either at the partner or at B.
            x = 3 if r["held"][1] == 5 else 0
            y = 3 if r["held"][2] in (5,6) else 0
            z = 3 if delay and not matched else 0
            assert x + y == 3 and r["transfers"] == [x,y,-y,z]
            # Both touched seams have hexagons on each side and share one.
            h2 = F(case["wait"],9)
            assert list(map(F,r["residual"])) == [x+z+h2*(y-2*x),h2*(x-2*y)]
            assert list(map(F,r["taps"])) == [x*h2,(y-x)*h2,0,-y*h2]


def test_supplier_controls():
    bench = RECEIPT["separateWorkBench"]
    assert bench["nativeDonorRemovalEnergy"] is None
    a,b,c = bench["controls"]
    assert a["supplied"] == [2,1] and b["supplied"] == [3,2] and c["supplied"] == [3,1]
    assert a["rungs"] == b["rungs"] == [2,4,2,4,2]
    assert c["rungs"] == [2,6,4,6,2]
    for rec in (a,b,c):
        assert rec["currents"] == [0,3,0,0,-3]
        assert rec["field"] == ["37/36"]*5
        assert rec["rungs"][1] - rec["rungs"][0] == 2*(rec["supplied"][0]-rec["supplied"][1])
