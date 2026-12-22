import json
from pathlib import Path

import numpy as np
from model.executable_model import carrier
from ...row_20.comparison_green.instrument import occupation, schedule
from . import field
from .instrument import central_spin, make_layers, native_turn, poles, radial_path, transfer

HERE=Path(__file__).resolve().parent


def test_native_three_qutrit_joint_circuit():
    path=radial_path(carrier.cell())
    z,b,w=central_spin(path[:2],np.sqrt(2.))
    active,_=native_turn(path[:2],np.sqrt(2.))
    column=[]
    for j in range(3):
        factors=[w if j==k else b for k in range(3)]
        column.append(np.kron(factors[0],np.kron(*factors[1:])))
    rays=np.stack(column,axis=1)
    actual=np.kron(active[:3,:3],np.eye(9))@rays
    contacts,d=make_layers(3)
    for a,c in contacts:
        tensor=actual.reshape(3,3,3,3)
        actual=((tensor+tensor.swapaxes(a,c))/2).reshape(27,3)
    k,_=transfer(3,z)
    np.testing.assert_allclose(actual@d,rays@d@k,atol=3e-14)


def test_green_age_comes_from_registered_local_offers():
    for board in (carrier.cell(),carrier.federation(0)):
        h,k,t,_,_=field.matched_age(board)
        menu=schedule(board)
        direct,_=occupation(board,[0],t,menu)
        assert k==len(menu)
        np.testing.assert_allclose(h,direct[:,0],atol=3e-13,rtol=0)


def test_calorimetric_clock_phase_and_source_switch():
    inputs=json.loads((HERE/"results.json").read_text())
    for lab in inputs["labs"].values():
        for branch in ("local_impulse","calibrated_envelope"):
            for wait,bank in lab["boards"]["320"]["records"][branch].items():
                th=bank["theory"]
                assert abs(sum(th["positions_per_mark_start"])+sum(th["first_minus_mark_arm"])-1)<1e-9
        angle=lab["spin_return"]["angle_interval"]
        # The source phase interval is independent of the travelling envelope read.
        assert angle[1]<0
        obs=lab["boards"]["320"]["records"]["calibrated_envelope"]["1"]["clock_phase_interval"]
        pred=lab["propagated_ray_pole_99"]["phase"]
        assert max(obs[0],pred[0])<min(obs[1],pred[1])
    g,_,_=central_spin((0,1),np.sqrt(2))
    p,_=poles(64,g)
    z=g*g/(2*g-1)
    assert min(abs(p-z))<1e-10
    assert abs(abs(1/(2*((1+g)/2)-1))-1)<1e-12

