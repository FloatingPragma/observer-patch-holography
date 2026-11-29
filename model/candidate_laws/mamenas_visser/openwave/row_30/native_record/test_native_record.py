"""Independent checks on the actual tags, physical corridors, and finite observer tapes."""
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_30.native_record import headline
from model.candidate_laws.mamenas_visser.openwave.row_30.native_record.controls import PROJECTORS, SWAP
from model.candidate_laws.mamenas_visser.openwave.row_30.native_record.receiver import restriction
from model.candidate_laws.mamenas_visser.openwave.row_30.native_record.routing import route, evolve
from model.executable_model.carrier import federation

HERE = Path(__file__).resolve().parent


def test_wires_preserve_two_unknown_entangled_registers_and_global_frame():
    rng = np.random.default_rng(431)
    state = np.zeros((6, 6, 4), complex)
    state[:3,3:] = rng.normal(size=(3,3,4)) + 1j*rng.normal(size=(3,3,4))
    state /= np.linalg.norm(state)
    state = state.reshape(36,4)
    swapped = SWAP @ state
    for sign, meter in zip((1,-1), PROJECTORS):
        out = (meter @ state).reshape(6,6,4)
        np.testing.assert_allclose(out[:3,3:], state.reshape(6,6,4)[:3,3:]/2)
        np.testing.assert_allclose(out[3:,:3], sign*swapped.reshape(6,6,4)[3:,:3]/2)
        np.testing.assert_allclose([np.linalg.norm(out[:3,3:])**2,np.linalg.norm(out[3:,:3])**2],
                                   [.25,.25], atol=5e-15)


def test_every_physical_handoff_and_both_rail_directions():
    rng = np.random.default_rng(433)
    for level in range(3):
        guide, board = route(level), federation(level)
        ids = list(range(board.n))
        marked = set(guide["A"]+guide["B"])
        for group in guide["swaps"]:
            a,b = group["logical"]
            previous = {s:ids[s] for s in marked}
            for u,v in group["primitive_swaps"]:
                assert v in board.neighbours[u]
                assert (ids[u] in marked) != (ids[v] in marked)
                ids[u],ids[v] = ids[v],ids[u]
            previous[a],previous[b] = previous[b],previous[a]
            assert all(ids[s] == previous[s] for s in marked)
        n = len(guide["A"])
        inp = rng.normal(size=(n,2))+1j*rng.normal(size=(n,2))
        _,_,coin = restriction(.42)
        turned = inp@coin.T
        direct = np.column_stack([np.roll(turned[:,0],1),np.roll(turned[:,1],-1)])/4
        np.testing.assert_allclose(evolve(inp,coin,guide),direct, atol=2e-14)
        q = 2*np.pi*3/n
        u = np.diag([np.exp(-1j*q),np.exp(1j*q)])@coin
        assert abs(np.linalg.det(u)-1)<1e-13
        assert abs(np.trace(u)-np.cos(q)*np.trace(coin))<1e-13


def test_reported_all_start_counts_stops_and_controls():
    receipt = json.loads((HERE/"results.json").read_text())
    assert receipt["summary"]["native_finite_shell_hits"] == 22
    assert receipt["summary"]["bounded_ordinary_shell_hits"] == 22
    assert receipt["summary"]["ordinary_exact_finite_spacing_hits"] == 5
    assert receipt["summary"]["parabolic_hits"] == receipt["summary"]["bypassed_wire_hits"] == 0
    for boards in receipt["labs"].values():
        for level,bank in boards.items():
            for mode in bank["modes"].values():
                for tag in ("time","bypass","terminal_path_read"):
                    for arm in mode[tag]["by_polarization"]:
                        for stopped in arm.values():
                            for counts in stopped.values():
                                assert len(counts)==8 and sum(counts)==2**38
            read = bank["two_source_fringe"]
            plus, minus, recorded = [read[x][0]/sum(read[x]) for x in
                                     ("coherent_plus","coherent_minus","path_read")]
            assert plus > .055 and minus == 0 and abs(plus-2*recorded)<1e-5
            assert bank["full_register_controls"]["unread_tag_single_visit_exchange"] == .5
            assert bank["full_register_controls"]["changed_same_stock_active_best_scalar_gate_fidelity"] < .54
            for direction,c in bank["pulse"]["counts"].items():
                n=len(route(int(level))["A"])
                assert c["position_then_losses"][1 if direction=="0" else n-1]==c["qualified"]


def test_independent_portable_rotation_and_measured_period():
    study = json.loads((HERE/"results.json").read_text())["labs"]["300431"]["0"]
    result = headline.run()
    assert result["native_handoffs"]==route(0)["primitives"]
    assert set(headline.GATEWAYS) <= set(federation(0).external)
    assert abs(headline.S-study["posted_setting"])<5e-13
    for mode in result["returns"]:
        lab = study["modes"][str(mode["winding"])]["comparison"]
        assert lab["observed_phase"][0]<=mode["routed_phase"]<=lab["observed_phase"][1]
        assert abs(mode["finite_shell_residual"])<5e-12
