"""Independent first-step clocks on the native edge lists. No voltage fit enters the solver."""
from fractions import Fraction
from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import cg

from model.executable_model import cell, federation

HERE = Path(__file__).resolve().parent
SIZES = (1,20,80,320)


def data(path):
    return json.loads((HERE/path).read_bytes())


@cache
def first_passage(size):
    board = cell() if size==1 else federation({20:0,80:1,320:2}[size])
    edges = np.asarray(board.seams)
    n = board.n
    # Generate the public uniform matching menu from its lexicographic rule.
    menus = []
    used = [set() for _ in range(n)]
    for i,j in edges.tolist():
        colour = len(menus) if size==1 else 0
        while colour in used[i] or colour in used[j]:
            colour += 1
        if colour==len(menus):
            menus.append([])
        menus[colour].append((i,j))
        used[i].add(colour)
        used[j].add(colour)
    k = len(menus)
    d = sum(0 in pair for match in menus for pair in match)
    assert d==len(used[0])==5 and k==(30 if size==1 else 8)
    # Each signed unlike-input SWAP projector gives 1/4 to each destination;
    # recompute both branch coefficients without invoking the field generator.
    orig = np.array([0.,1.,0.,0.])
    swapped = orig.reshape(2,2).T.reshape(-1)
    movement = sum(((orig+sign*swapped)[2]/2)**2 for sign in (1,-1))
    assert movement==.5
    rows = np.repeat(np.arange(len(edges)),2)
    inc = sparse.coo_matrix((np.tile([1.,-1.],len(edges)),(rows,edges.ravel())),
                            shape=(len(edges),n)).tocsr()
    step = (sparse.eye(n,format="csr") - movement/k*(inc.T@inc)).tocsr()
    one = np.ones(n)
    np.testing.assert_allclose(step@one,one,atol=2e-15)
    # Kill on reaching home. Charge the probability of a home-local offer on
    # each step, including a step in which that event itself absorbs the marker.
    killed = sparse.eye(n-1,format="csr")-step[1:,1:]
    remote, status = cg(killed, np.full(n-1,d/k), rtol=3e-14,atol=0,maxiter=12*n)
    assert status==0
    hitting = np.r_[0.,remote]
    assert np.max(abs(killed@remote-d/k)) < 3e-9
    adjacency = (inc.T@inc).astype(bool).astype(float)
    distance = shortest_path(adjacency,indices=0,unweighted=True).astype(int)
    return board,step,d,k,hitting,distance


def test_native_cell_exact_grounded_clock_and_no_fit_field():
    b,_,d,_,calculated,r = first_passage(1)
    H = [Fraction((0,22,28,30)[t]) for t in r]
    g = [Fraction(35,180),Fraction(2,180),Fraction(-7,180),Fraction(-10,180)]
    mean = sum(H)/b.n
    for port,h in enumerate(H):
        lap = sum(h-H[other] for other in b.neighbours[port])
        assert lap==(2*d if port else -2*d*(b.n-1))
        assert (mean-h)/(2*d*b.n)==g[r[port]]
        assert abs(calculated[port]-float(h))<4e-12


def test_all_archived_directed_legs_and_wrong_direction_mutation():
    original = data("../return_rod/results.json")["boards"]
    pairs = 0
    for n in SIZES:
        board,_,d,_,hitting,distance = first_passage(n)
        different = False
        for r,shell in original[str(n)]["shells"].items():
            for j,outward,returned,lo,hi in shell["target_outward_return_half_lo_hi"]:
                assert distance[j]==int(r)
                assert abs(hitting[j]-returned) < 3e-6
                assert lo-1e-6<=(outward+hitting[j])/2<=hi+1e-6
                if abs(outward-returned)>1 and board.degree[j]!=d:
                    different=True
                pairs+=1
        assert different==(n!=1)
    assert pairs==482


def test_return_clock_predicts_every_original_sector_and_ramsey_shell_at_its_actual_age():
    original = data("../comparison_green/results.json")
    for n in SIZES:
        b,step,d,k,hitting,r = first_passage(n)
        archived = [next(v for v in lab["boards"] if v["cells"]==n) for lab in original["labs"]]
        T = archived[0]["ages"]
        C = 2*d*b.n
        centred = hitting - hitting.mean()
        forward = centred.copy()
        # Deliberately keep a genuine pre-mixing check at seven steps. The two
        # computations start on different registers, clock H and point-source q.
        load = np.full(b.n,-1/b.n)
        load[0]+=1
        partial = np.zeros(b.n)
        for i in range(T):
            forward = step@forward
            if i<7:
                partial += load/(2*k)
                load = step@load
            if i==6:
                np.testing.assert_allclose((forward-centred)/C,partial,rtol=0,atol=3e-12)
        absolute = (forward-centred)/C
        assert abs(absolute.mean()) < 4e-12
        for bb in archived:
            for label,v in bb["panels"]["0"]["reads"].items():
                if not label.startswith("shell_"):
                    continue
                m = r==int(label.split("_")[1])
                value = float(absolute[m].mean())
                stationary = float((-centred[m]/C).mean())
                assert abs(value-v["finite_prediction"])<2e-9
                assert abs(stationary-v["stationary_prediction"])<2e-9
                assert all(v[name][0]<=value<=v[name][1] for name in ("clock_99","sector_99"))


def test_new_relative_receipt_covers_the_native_return_solution():
    receipt = data("results.json")
    assert receipt["schema"]=="oph.mv.row20.return-leg-field.v1"
    original = data("../comparison_green/results.json")
    for n in SIZES:
        b,_,d,_,hitting,r = first_passage(n)
        runs = [next(s for s in l["boards"] if s["cells"]==n)["panels"]["0"]["reads"]
                for l in original["labs"]]
        for group in receipt["boards"][str(n)]["windows"].values():
            for check in group["drops"]:
                a,c = check["from"],check["to"]
                stationary = float((hitting[r==c].mean()-hitting[r==a].mean())/(2*d*b.n))
                lo,hi = check["stationary_voltage_difference"]
                assert lo-2e-9<=stationary<=hi+2e-9
                finite = runs[0][f"shell_{a}"]["finite_prediction"]-runs[0][f"shell_{c}"]["finite_prediction"]
                low,high=check["predicted_voltage_difference"]
                assert low-2e-9 <= finite <=high+2e-9
                for lab in check["labs"].values():
                    for name in ("direct_clock","direct_sector","shared_blank_clock","shared_blank_sector"):
                        assert lab[name][0] <= finite <= lab[name][1]
