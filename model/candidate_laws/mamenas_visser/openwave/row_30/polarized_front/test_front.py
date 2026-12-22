import json
import math
from pathlib import Path

import numpy as np

from model.executable_model import carrier
from .front import BLANK, SECOND, START, first_active, front, launch, one_edge_controls, pure
from .accessible.__main__ import edge_calibration


HERE = Path(__file__).resolve().parent


def test_clean_source_and_unconditioned_front_from_full_histories():
    d = json.loads((HERE/"results.json").read_bytes())
    ray, signs, _ = launch()
    assert abs(sum(signs)-.5)<1e-13
    np.testing.assert_allclose(pure(ray).imag,0,atol=2e-14)
    shells, logp, paths = front(carrier.cell(),ray)
    assert [len(s) for s in shells] == [1,5,5,1]
    assert paths[shells[-1][0]] == 10
    for lab in d["labs"]:
        for panel,shell in zip(lab["front"],shells[1:],strict=True):
            p = sum(signs)*math.exp(logp[min(shell)])
            assert panel["original_interval_99"][0] <= p <= panel["original_interval_99"][1]
            assert sum(panel["counts"])==d["shots_per_simulated_bank"]
            assert panel["remote_hits"] == panel["counts"][1]+panel["counts"][3]
    assert d["cell_full_word_max_error"]<1e-12


def test_complex_plate_resolves_handedness_after_exchange():
    board=carrier.cell()
    right=(BLANK+1j*SECOND)/math.sqrt(2)
    y=min(board.neighbours[START])
    ordinary, exchanged=one_edge_controls(board,y,right)
    other, reversed_exchange=one_edge_controls(board,y,right.conj())
    np.testing.assert_allclose(ordinary,other,atol=2e-14)
    circular=pure(right)-pure(right.conj())
    assert np.trace(circular@(exchanged-reversed_exchange)).real > .05


def test_original_start_trigger_bound_for_finite_witness_banks():
    for witnesses in (1,2,16,100):
        for angle in (.01,.03,.4):
            d=math.sin(angle)**2
            hit=first_active(16,1/6,d,witnesses)
            assert np.isclose(hit,1-(1-(1-(1-d/2)**witnesses)/6)**16)
            assert hit <= 16*witnesses*angle**2/12


def test_gateway_components_and_all_published_plate_counts():
    d = json.loads((HERE/"accessible/results.json").read_bytes())
    for result in d["boards"]:
        assert sum(int(size)*n for size,n in result["component_ports_by_multiplicity"].items())==result["ports"]
        assert sum(g["unreachable"] for g in result["shells"])==result["ports"]-result["reachable_ports"]
        for a,b in result["zero_turn_gateways"]:
            assert a//12!=b//12 and edge_calibration(a%12,b%12)==0
        if result["inert_gateway_control"]:
            check=result["inert_gateway_control"]
            assert check["remote_orthogonal_native_and_exchanged"]==[0,1]
            assert check["ab_negative_if_opposed"]==.5
