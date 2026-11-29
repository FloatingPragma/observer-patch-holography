"""Regressions for moving the receiver center and for the independent field audit."""
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_20.far_field_audit import audit


def load(p):
    return json.loads(p.read_text())


def raw_dist(cells,src):
    adj=[[] for _ in range(12*cells)]
    for a,b in audit.edges_for(cells):
        adj[a].append(b)
        adj[b].append(a)
    ds={src:0}
    queue=deque([src])
    while queue:
        u=queue.popleft()
        for v in adj[u]:
            if v not in ds:
                ds[v]=ds[u]+1
                queue.append(v)
    return np.array([ds[i] for i in range(len(adj))])


def test_source_three_regroups_actual_antipodal_raw_counts_and_both_labs_fit():
    records=load(audit.HERE/"results.json")["labs"]
    ds0,ds3=raw_dist(1,0),raw_dist(1,3)
    assert np.all(ds0+ds3==3)
    for lab in load(audit.SOURCES)["labs"]:
        data=records[str(lab["seed"])]["boards"]["1_source_3"]
        assert data["raw_bank_membership"]=={str(i):[f"shell_{3-i}"] for i in range(4)}
        old=lab["boards"][0]["panels"]["3"]
        v=[old["reads"][f"shell_{3-i}"]["clock_99"] for i in (1,2,3)]
        forecast=[(4*y-x)/3 for x,y in product(v[0],v[1])]
        bounds=[v[2][0]-max(forecast),v[2][1]-min(forecast)]
        for name in ("near","far"):
            win=data["windows"][name]
            np.testing.assert_allclose(win["results"]["hop"]["historical_recipe"],bounds,atol=3e-12,rtol=0)
            assert bounds[0]<0<bounds[1] and win["historical_origin_zero_hop"][0]>.16
            assert win["results"]["timed"]["conditional_common_blank_clock_99"][1]<0


def test_arbitrary_center_uses_receiver_banks_when_old_shells_cross():
    b=load(audit.SOURCES)["labs"][0]["boards"][0]
    panel=b["panels"]["0"]
    ds0,ds1=raw_dist(1,0),raw_dist(1,1)
    by_receiver=audit.source_shells(panel,ds0,ds1,[.09,.10],b["ages"]/60,"binomial")
    members=sorted(np.flatnonzero(ds1==1))
    assert set(by_receiver[1]["raw_banks"])=={f"vertex_{i}" for i in members}
    vertex=[audit.read_bank(panel["reads"][f"vertex_{i}"],[.09,.10],b["ages"]/60,"binomial")["clock"] for i in members]
    assert np.allclose(by_receiver[1]["clock"],np.mean(vertex,axis=0))
    incomplete={"reads":{k:v for k,v in panel["reads"].items() if k.startswith("shell_")}}
    with pytest.raises(ValueError,match="receiver-resolved"):
        audit.source_shells(incomplete,ds0,ds1,[.09,.10],b["ages"]/60,"binomial")


def test_source_zero_replays_both_original_windows_on_all_four_boards():
    report=load(audit.HERE/"results.json")
    for name,digest in report["sha256"].items():
        assert sha256((audit.HERE.parents[5]/name).read_bytes()).hexdigest()==digest
    for lab in load(audit.SOURCES)["labs"]:
        by_board=report["labs"][str(lab["seed"])]["boards"]
        for old in lab["boards"]:
            cells=old["cells"]
            data=by_board[f"{cells}_source_0"]
            expected_radii=range(old["hop_eccentricity"]+1)
            assert data["raw_bank_membership"]=={str(r):[f"shell_{r}"] for r in expected_radii}
            assert data["max_difference_from_archived_interval"]<2e-10
            assert data["max_one_way_difference_from_old_timing"]<1e-8
            for name,w in data["windows"].items():
                orig=old["panels"]["0"][name+"_hop_fit"]["held_minus_forecast"]
                np.testing.assert_allclose(w["results"]["hop"]["historical_recipe"],orig,atol=5e-12,rtol=0)
                for kind in ("hop","timed","inverse_mean"):
                    res=w["results"][kind]
                    tests=res["all_noncalibration_shells_r_clock_lo_hi_tag_lo_hi"]
                    assert {r for r,*_ in tests}==set(expected_radii)-{0,*w["calibrating"]}
                    if cells!=1 or kind!="hop":
                        assert res["conditional_common_blank_clock_99"][1]<0
                        assert res["common_blank_tag_99"][1]<0
                    else:
                        assert res["conditional_common_blank_clock_99"][0]<0<res["conditional_common_blank_clock_99"][1]


def test_shape_is_invariant_to_global_clock_and_gauge_and_cell_rod_is_exact():
    hop={r:Fraction(1,r) for r in (1,2,3)}
    inv=dict(zip((1,2,3),(Fraction(1,r) for r in (22,28,30)),strict=True))
    v={1:Fraction(1,90),2:-Fraction(7,180),3:-Fraction(1,18)}
    assert audit.scalar_residual(v,hop,(1,2),3)==0
    assert audit.scalar_residual(v,inv,(1,2),3)==-Fraction(1,225)
    for xs in (hop,inv):
        # Changing voltage gauge and converting the source clock by K/d
        # affects the two fitted constants but preserves every held discrepancy.
        assert audit.scalar_residual({k:w+17 for k,w in v.items()},{k:w/6 for k,w in xs.items()},(1,2),3)==audit.scalar_residual(v,xs,(1,2),3)


def test_closed_source_flux_matches_nested_volume_and_grounded_exterior_is_a_distinct_preparation():
    by_board=next(iter(load(audit.HERE/"results.json")["labs"].values()))["boards"]
    for k,d in by_board.items():
        diag=d["diagnostic"]
        for radius,cut,fraction,flux,_ in diag["r_edges_fraction_enclosed_unit_flux_mean_gradient_minus_equal_edge_drop"]:
            assert cut>0 and abs(flux+fraction-1)<3e-12
        assert diag["uniform_invariance_sup_discrepancy"]<1e-12
        assert diag["finite_age_difference_including_stationary_error"]<1e-5
        if d["ports"]>12:
            assert diag["degree_distribution_one_offer_drift_tv"]>0
            for mode in ("hop","timed"):
                f=d["windows"]["far"]["results"][mode]
                assert f["outer_grounded_prediction_residual"]<f["stationary_prediction_residual"]<0


def test_measured_dipole_cancels_volume_drain_and_contains_its_exact_finite_potential():
    reports=load(audit.HERE/"results.json")["labs"]
    for lab in reports.values():
        dipole=lab["measured_cell_dipole"]
        for r,w in enumerate((.25,.05,-.05,-.25)):
            for bounds in dipole["home_shells"][str(r)].values():
                assert bounds[0]<=w<=bounds[1]
        assert all(lo<=1<=hi for lo,hi in dipole["cut_fluxes_99"])
        lo,hi=dipole["hop_held_residual_99"]
        assert lo<=-1/6<=hi<0

