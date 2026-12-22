"""Independent graph, pulse, Green-shape, boundary and cross-board checks."""
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse.csgraph import shortest_path

from model.executable_model import federation

HERE = Path(__file__).resolve().parent


def recorded():
    return json.loads(gzip.decompress((HERE/"records.json.gz").read_bytes()))["boards"]


def test_private_pulse_records_reconstruct_all_original_ranges():
    for level in range(3):
        board = federation(level)
        distances = shortest_path(board.adjacency(),indices=0,unweighted=True).astype(int)
        studies = recorded()[str(board.cells)]["labs"]
        for lab in studies:
            pulse = lab["pulse_records"]
            np.testing.assert_array_equal(2*distances,pulse["roundtrip_epochs"])
            tags = np.asarray(pulse["true_key_by_response_zero_one_erasure"])
            assert np.all(tags.sum(axis=(1,2))==32)
            assert tags[:,0,1].sum()==tags[:,1,0].sum()==0
            assert np.min(tags[:,0,0]+tags[:,1,1])>0
            assert pulse["cut_returns_erasures"]==[0,32]
            for target, hops in pulse["example_hop_bright_counts"].items():
                t = int(target)
                assert len(hops)==2*distances[t]
                kept, previous = 32,0
                for i,(a,b,counts) in enumerate(hops):
                    assert a==previous and b in board.neighbours[a] and sum(counts)==kept
                    kept -= counts[0]
                    previous = b
                    if i+1==distances[t]:
                        assert previous==t
                assert previous==0 and kept==tags[t,0,0]+tags[t,1,1]


def test_angular_registry_with_an_independent_cell_graph_and_fourier_green():
    # The spherical radial differential identities are equivalent to these
    # two integrated Gauss fluxes; compare numerical derivatives away from the poles.
    x=np.linspace(.15,2.91,40)
    for power, f, exact in (
        (1,lambda t:-np.log(2*np.sin(t/2)),lambda t:-(1+np.cos(t))/2),
        (2,lambda t:(np.pi-t)/np.tan(t),lambda t:-np.sin(t)*np.cos(t)-(np.pi-t))):
        h=1e-6
        flux=(f(x+h)-f(x-h))/(2*h)*np.sin(x)**power
        np.testing.assert_allclose(flux,exact(x),atol=2e-9)
    for n,data in recorded().items():
        angles=np.asarray(data["angular_centres"])
        labels=np.ceil(angles*6/np.pi).astype(int)
        assert np.sum(labels==0)==1 and labels[0]==0
        for lab in data["labs"]:
            for key,read in lab["angular_field"]["bins"].items():
                d=angles[labels==int(key)]
                assert len(d)==read["owner_cells"]
                if not len(d):
                    continue
                c=2*np.sin(d/2)
                assert abs(np.mean(-np.log(c))-read["model_means"]["sphere_2d"])<1e-13
                assert abs(np.mean(1/c)-read["model_means"]["chord_3d"])<1e-13
                assert read["terminal_ports"]==12*len(d)
                assert sum(read["source"]["X"])==sum(read["uniform"]["sector"])==2**40
                assert read["clock_99"][0]<=read["finite_clock"]<=read["clock_99"][1]


def test_every_archived_fit_and_common_amplitude_with_a_linear_program():
    old=json.loads((HERE.parent/"comparison_green/results.json").read_bytes())
    for n,candidate in recorded().items():
        for i,lab in enumerate(candidate["labs"]):
            o=next(b for b in old["labs"][i]["boards"] if b["cells"]==int(n))
            previous=o["panels"]["0"]
            for site in ("near","far"):
                got=lab["archived_clock_with_pulse_ranges"]["archived_"+site]
                expected=previous[site+"_hop_fit"]
                idx=str(got["indices"][-1])
                np.testing.assert_allclose(got["shapes"]["flat_3d"]["held"][idx]["held_minus_prediction"],
                                           expected["held_minus_forecast"],atol=2e-10)
            panel=lab["angular_field"]
            bands=[v for v in panel["bins"].values() if v["owner_cells"]]
            for shape,result in panel["forecasts"]["shapes"].items():
                ab,obs=[],[]
                for v in bands:
                    x=v["model_means"][shape]
                    ab.extend([[x,1],[-x,-1]])
                    obs.extend([v["clock_99"][1],-v["clock_99"][0]])
                success=linprog([0,0],A_ub=ab,b_ub=obs,bounds=[(None,None)]*2,method="highs").success
                assert success==result["all_intervals_one_gain_gauge"]


def test_exact_native_shell_current_and_boundary_witnesses():
    info=json.loads((HERE/"boundary.json").read_bytes())["boards"]
    for k in range(3):
        board=federation(k)
        d=shortest_path(board.adjacency(),indices=0,unweighted=True).astype(int)
        for key,record in info[str(board.cells)]["shells"].items():
            r=int(key)
            cut=sum((d[i]<=r)!=(d[j]<=r) for i,j in board.seams)
            assert Fraction(cut,r*(r+1))==Fraction(record["unit_radial_flux"])
            for value,p,m,n in record["min_max_laplacian_witness"]:
                assert d[p]==r
                f=Fraction(1,r)
                measured=sum(f-Fraction(1,int(d[q])) for q in board.neighbours[p])
                assert measured==Fraction(value)
                assert (m,n)==(sum(d[q]<r for q in board.neighbours[p]),sum(d[q]>r for q in board.neighbours[p]))


def test_actual_cross_board_intervals_and_explicit_common_witness():
    boards=recorded()
    data=json.loads((HERE/"exterior.json").read_bytes())
    for n in ("80","320"):
        for lab in boards[n]["labs"]:
            for band in ("2","3","4","5","6"):
                reading=lab["angular_field"]["bins"][band]
                forecast=.393*reading["model_means"]["sphere_2d"]+.074
                assert reading["clock_99"][0] <= forecast <= reading["clock_99"][1]
    for label,fields in data["shapes"].items():
        observed=[v["compatible"] for l in fields["other_board_no_refit"] for b,v in l.items() if b!="1"]
        assert sum(observed)=={"flat_3d":2,"flat_2d":4,"chord_3d":2,"sphere_2d":10,"sphere_3d":2}[label]
        if label=="sphere_2d":
            lo,hi=fields["common_gain_range_two_sizes_two_labs"]
            assert lo<.393<hi
        else:
            assert fields["common_gain_range_two_sizes_two_labs"] is None
