"""Independent finite product simulation, Green-square identity and raw-bank controls."""
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

from model.executable_model import cell
from ..comparison_green.instrument import one_contact
from .field import resolvent_trace, return_sequence


def test_finite_product_and_nonaliased_signed_clock():
    board = cell()
    native = one_contact((0,1),1,0,"retained")
    assert np.array_equal(native[:,[1,2]], np.full((2,2),.25))
    moved = Fraction(1,60)
    size = board.n
    product = {(0,0):Fraction(1)}
    marginal = [Fraction(i==0) for i in range(size)]
    weights = return_sequence(9)
    for t in range(9):
        wt = Fraction(math.comb(2*t,t),4**t)
        assert math.isclose(weights[t],float(wt),abs_tol=1e-16)
        assert [product.get((x,0),0) for x in range(size)] == [wt*p for p in marginal]
        out = {}
        pnew = [Fraction(0)]*size
        for (i,z),q in product.items():
            for j,prob in [(i,1-board.degree[i].item()*moved),
                           *[(k,moved) for k in board.neighbours[i]]]:
                for dz,num in [(-1,1),(0,2),(1,1)]:
                    key = (j,z+dz)
                    out[key] = out.get(key,0)+q*prob*Fraction(num,4)
        for i,p in enumerate(marginal):
            pnew[i] += p*(1-len(board.neighbours[i])*moved)
            for j in board.neighbours[i]:
                pnew[j] += p*moved
        product, marginal = out,pnew
        assert sum(product.values())==1


def test_square_of_the_return_field_is_original_neutral_green():
    board = cell()
    L = board.laplacian()
    neutral = np.eye(board.n)-np.ones((board.n,board.n))/board.n
    H = np.column_stack([resolvent_trace(L,v,32) for v in neutral.T])
    np.testing.assert_allclose(H@H, np.linalg.pinv(L.toarray()),rtol=0,atol=2e-14)
    np.testing.assert_allclose(L@H@H, neutral,rtol=0,atol=2e-14)


def test_all_banks_and_geometry_decisions():
    record = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in record["labs"]:
        assert lab["calibration"]["two_clock_sign_counts_pp_pm_mp_mm"]["same"] == [record["shots"],0,0,0]
        for board in lab["boards"]:
            for shell in board["shells"]:
                for arm,pair in shell["source_reference_banks"].items():
                    for bank in pair:
                        assert all(sum(counts)==record["shots"] for counts in bank.values())
                    if arm=="drift" and shell["r"]>0:
                        assert pair[0]["sector"][0]==0
            for spec in ("near","far"):
                assert not board["tests"]["returned"][spec]["compatible"]
                assert board["tests"]["ungated"][spec]["compatible"]==(board["cells"]==1)
    for region in ("near","far"):
        sq=record["external_square_sheet"]["arms"]
        assert abs(sq["returned"][region]["held_minus_fit_over_first_drop"])<.002
        assert abs(sq["ungated"][region]["held_minus_fit_over_first_drop"])>.2
