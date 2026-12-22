"""Independent reconstructions of the timed rod and the archived field comparison."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy
from scipy.sparse.csgraph import shortest_path

from model.executable_model import cell, federation

HERE = Path(__file__).resolve().parent


def records():
    return json.loads((HERE/"results.json").read_text())


def test_exact_rational_absorption_from_each_native_cell_edge():
    b = cell()
    lap = sympy.zeros(b.n)
    for a,z in b.seams:
        lap[a,a] += 1
        lap[z,z] += 1
        lap[a,z] -= 1
        lap[z,a] -= 1
    expected = {1:22,2:28,3:30}
    rows = records()["boards"]["1"]["shells"]
    def hit(x,y):
        kept = [i for i in range(b.n) if i!=y]
        return (lap.extract(kept,kept).inv()*sympy.ones(len(kept),1)*10)[kept.index(x)]
    for d,shell in rows.items():
        for y,out,back,lo,hi in shell["target_outward_return_half_lo_hi"]:
            true_out, true_back = hit(0,y),hit(y,0)
            assert true_out == true_back == expected[int(d)]
            assert lo <= expected[int(d)] <= hi
            assert abs(out-float(true_out))+abs(back-float(true_back)) < 1e-9
    v1,v2,v3 = Fraction(1,90), Fraction(-7,180), Fraction(-1,18)
    x1,x2,x3 = [1/Fraction(r) for r in (22,28,30)]
    assert v3-(v2+(v1-v2)*(x3-x2)/(x1-x2)) == -Fraction(1,225)


def test_next_local_opportunity_without_matrix_inversion():
    # Sum possible silent bookings before the next local offer. Every
    # omitted tail has mass at most (25/30)^200 per step on the cell.
    board = cell()
    n = board.n
    for target, receipt in records()["cell_first_passage_laws"].items():
        target = int(target)
        silent, local = np.zeros((2*n,2*n)), np.zeros((2*n,2*n))
        # State n denotes the completed return; it is absorbing.
        for start in range(2*n):
            flag, site = divmod(start,n)
            for a,b in board.seams:
                branch = local if 0 in (a,b) else silent
                moved = b if site==a else a if site==b else site
                for at in (site,moved):
                    end = at + n*int(flag or at==target)
                    branch[start, n if start==n else end] += .5/len(board.seams)
        no_tick_run = np.eye(2*n)
        next_tick = np.zeros_like(silent)
        for _ in range(200):
            next_tick += no_tick_run@local
            no_tick_run = no_tick_run@silent
        initial = np.eye(2*n)[0]
        at16 = (initial@np.linalg.matrix_power(next_tick,16))[n]
        assert abs(at16-receipt["local_bins"][0]) < 2e-12
        # Equal mean global/local cadence cannot be substituted in the CDF.
        global96 = (initial@np.linalg.matrix_power(silent+local,96))[n]
        assert abs(global96-at16) > 1e-4


def test_same_receiver_enrollment_and_held_clocks_in_every_board_and_lab():
    receipt = records()
    source = json.loads((HERE.parent/"comparison_green/results.json").read_text())
    boards = [cell(),*(federation(i) for i in range(3))]
    for network,k in zip(boards,("1","20","80","320"),strict=True):
        timing = receipt["boards"][k]
        distance = shortest_path(network.adjacency(),indices=0,unweighted=True)
        for shell,v in timing["shells"].items():
            targets = v["target_outward_return_half_lo_hi"]
            assert {r[0] for r in targets} == set(np.flatnonzero(distance==int(shell)))
            reciprocal = sum(2/(r[1]+r[2]) for r in targets)/len(targets)
            assert v["mean_reciprocal_distance_interval"][0]<=reciprocal<=v["mean_reciprocal_distance_interval"][1]
        for original, measured in zip(source["labs"],receipt["labs"],strict=True):
            archived = next(b for b in original["boards"] if b["cells"]==network.cells)["panels"]["0"]
            for venue in ("near","far"):
                got = measured["held_voltage_tests"][k][venue]
                radii = archived[venue+"_hop_fit"]["radii"]
                vs = [archived["reads"]["shell_"+str(d)]["clock_99"] for d in radii]
                xs = [timing["shells"][str(d)]["mean_reciprocal_distance_interval"] for d in radii]
                assert got["observed_clock_intervals"]==vs and got["graph_cohorts"]==radii
                assert xs[0][0]>xs[1][1]>xs[2][1] and got["decreasing_reciprocal_means"]
                predictions = []
                for x,y,z,v,w in product(*xs,*vs[:2]):
                    slope = (v-w)/(x-y)
                    predictions.append(v+slope*(z-x))
                assert np.allclose(got["forecast"],[min(predictions),max(predictions)],atol=3e-12,rtol=0)
                assert np.allclose(got["held_minus_forecast"],
                                   [vs[2][0]-max(predictions),vs[2][1]-min(predictions)],atol=5e-12,rtol=0)
                assert got["held_minus_forecast"][1]<0 and got["compatible"] is False
    assert receipt["boards"]["20"]["shells"]["5"]["span_over_targets"][1] > receipt["boards"]["20"]["shells"]["6"]["span_over_targets"][0]


def test_both_raw_elapsed_counters_and_acknowledgement_controls():
    r = records()
    for lab in r["labs"]:
        for target,bank in lab["local_cell_timing"].items():
            hist = bank["exact_elapsed_histogram_timeout_last"]
            n = r["samples_per_timing_bank"]
            assert sum(hist)==n and hist[0]==hist[1]==0
            cuts = r["cutoff_home_offers"]
            bins = [sum(hist[a+1:b+1]) for a,b in zip([-1]+cuts,cuts+[cuts[-1]+1],strict=True)]
            assert bins==bank["cutoff_bin_counts_including_timeout"]
            theory = r["cell_first_passage_laws"][target]["local_bins"]
            assert max(abs(a/n-b) for a,b in zip(bins,theory,strict=True))<bank["simultaneous_bin_radius"]
            cut = bank["same_histories_with_acknowledgement_cut"]
            assert cut["accepted"]==0 and cut["timeouts"]==n and cut["last_home_counter"]==512
            assert cut["unmarked_home_arrivals_after_remote_visit"]>=n-bins[-1]
            assert cut["ever_at_target"]>=bank["ever_at_target"]>=n-bins[-1]
            assert min(bank["contact_counts_plus_stay_plus_move_minus_stay_minus_move"])>0
    assert r["delivered_control"]=={"target_reached":0,"acknowledged_return":0,"timeout_probability":1}
