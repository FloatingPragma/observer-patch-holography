"""Probe whether the native vacuum can feed the charged branch's reference."""

import argparse
from hashlib import sha256
from itertools import permutations, product
import json
from math import log, pi, sqrt

import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

from model.experiments.joined_seam.replay import LOADS, VACANT, WEAK_UP, WEAK_DOWN, charged_write
from ...particles.standard_model.gauge_mass_constraints import port_service
from .compact_lepton_tag import HERE, SOURCE


OUT = HERE / "vacuum-threshold-scan.json"
SHOTS = 1 << 18
RADIUS = sqrt(log(2 * 512 / .01) / (2 * SHOTS))
STRENGTH = .3
TRAIN_TIME = pi / (2 * STRENGTH)
HELD_TIME = .61 * TRAIN_TIME
TRAIN = np.arange(10, 18.01, .5)
HELD = np.arange(10.25, 17.76, .5)


def native_ledger():
    nc = tuple(int(i in (1, 2, 3)) for i in range(7))
    nw = tuple(int(i in (WEAK_UP, WEAK_DOWN)) + 2 * int(i == 6) for i in range(7))
    sy = tuple(2*c-3*w for c,w in zip(nc,nw,strict=True))
    # Every admissible local write and stock permutation leaves both counts.
    transitions = 0
    for a,b in product(range(7), repeat=2):
        for (_, _, l,r), amp in charged_write(a,b).items():
            assert amp != 0
            assert (nc[a]+nc[b],nw[a]+nw[b]) == (nc[l]+nc[r],nw[l]+nw[r])
            transitions += 1
    promoted = [*port_service()]
    assert all(abs(np.trace(h)) < 1e-12 and (h[:3,3:] == 0).all() and (h[3:,:3] == 0).all() for h in promoted)
    assert (np.linalg.matrix_rank(np.stack([h.ravel() for h in promoted])) == 12)
    assert sy[VACANT] == 0 and sy[WEAK_UP] == -3
    # At full trace-balanced symmetry, a vacuum transition is neutral under
    # 6Y and changes the nonnegative counts in integer multiples of (3,2).
    allowed = [(c,w) for c,w in product(range(13), repeat=2) if 2*c == 3*w]
    assert allowed == [(3*i,2*i) for i in range(5)]
    shifts = [sp.Matrix([1,2]), sp.Matrix([2,2]), sp.Matrix([2,sp.Rational(4,3)])]
    counts = sp.Matrix([[2,3]])  # columns weak, colour
    assert counts.nullspace() == [sp.Matrix([-sp.Rational(3,2),1])]
    assert [5+(counts*x)[0] for x in shifts] == [13,15,13]
    return {"write_columns":49,"nonzero_write_outcomes":transitions,"stock_count_colour":nc,"stock_count_weak":nw,
            "six_Y_by_slot":sy,"visible_current_rank":12,"minimum_nonvacuum_singlet_counts_colour_weak":[3,2],
            "charge_only_neutral_upper_changes_six_Y":sy[WEAK_UP], "all_singlet_threshold_offset_row_weak_colour":[2,3],
            "uncalibrated_weak_colour_direction":[3,-2],
            "scope":"Native primary write columns, compiled port turns, same-stock swaps and their adjoints, with independently neutral weighted ancillas. Sharp reports cannot modify either stock count."}


def survey():
    raw = SOURCE.read_bytes()
    birth = json.loads(raw)["measurements"][0]["fixture"]
    owner = birth["cells"][birth["partner_index"]]["offset"]
    assert owner == 1014049
    edges = {tuple(sorted(e)) for e in birth["local_edges"]}
    anchor = birth["partner_internal_port"]
    neighbours = sorted(y if x == anchor else x for x,y in edges if anchor in (x,y))
    cycle = next(s for s in permutations(neighbours) if s[0] == neighbours[0] and
                 all(tuple(sorted((a,b))) in edges for a,b in zip(s, s[1:]+s[:1])))
    assert len(cycle) == 5
    four = next(s for s in permutations(range(12),4) if s[0]==anchor and
                all(tuple(sorted((a,b))) in edges for a,b in zip(s,s[1:]+s[:1])))
    controls = []
    for route, palette, e0 in ((cycle,(1,2,3,WEAK_UP,WEAK_DOWN),5),(four,(1,2,3,6),20)):
        n=len(route)
        basis = list(permutations(range(n)))
        antisymmetric = np.array([(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:]) for p in basis]) / sqrt(len(basis))
        assert abs(float(antisymmetric@antisymmetric)-1) < 1e-14
        Hdet = np.zeros(len(basis))
        for a in range(n):
            b = (a+1)%n
            swap = []
            for p in basis:
                v = list(p); v[a],v[b]=v[b],v[a]; swap.append(basis.index(tuple(v)))
            assert np.array_equal(antisymmetric[swap],-antisymmetric)
            contrast = np.array([8*(LOADS[palette[p[a]]]-LOADS[palette[p[b]]])**2 for p in basis])
            Hdet += (antisymmetric-antisymmetric[swap])/2 + contrast*antisymmetric
        assert np.max(abs(Hdet-e0*antisymmetric)) < 1e-13
        # Treat the weak double as its determinant representation. This
        # evaluates all twelve common gauge directions on both source rails.
        for h in port_service():
            if n == 4:
                hp=np.zeros((4,4),complex)
                hp[:3,:3]=h[:3,:3]
                hp[3,3]=np.trace(h[3:,3:])
                h=hp
            wave = {}
            for p, amp in zip(basis,antisymmetric,strict=True):
                for j,s in enumerate(p):
                    for t in range(n):
                        q=p[:j]+(t,)+p[j+1:]
                        wave[q]=wave.get(q,0)+h[t,s]*amp
            assert max(map(abs,wave.values())) < 1e-13
        controls.append({"material_ring":[int(i) for i in route],"stock_palette":palette,"determinant_columns":len(basis),
                         "native_local_ring_energy":e0,"net_electric_charge_numerator_over_3":1+1+1-3,
                         "vacant_ring_energy":0,"tracebalanced_current_controls_passed":12})
    return {"station":owner,"mount_from_sha256":sha256(raw).hexdigest(), "ring_controls":controls,
            "scope":"Two held rings on the receiving cell with other contacts parked. The native birth does not prepare either mixed colour–weak singlet. The coherent singlet detectors use a common transported port chart."}


def probability(e, w, t, strength):
    d = np.sqrt((e-w)**2+4*strength**2)
    return (2*strength*np.sin(d*t/2)/d)**2


def acquire(e, blocks, rng, strength):
    out=[]
    for point, duration in blocks:
        difference=(point-e)/2
        # Removing the common phase keeps an independent matrix exponential
        # accurate in the higher-energy chamber without shifting any line.
        hs=np.array([[difference,strength],[strength,-difference]])
        p=float(abs(expm(-1j*duration*hs)[1,0])**2)
        if strength:
            assert abs(p-probability(e,point,duration,strength)) < 1e-14
        else:
            assert p == 0.0
        n=int(rng.binomial(SHOTS,min(p,1.0)))
        out.append({"weight_gap":float(point),"duration":duration,
                    "joint_word_counts_vacant_weight_up__singlet_weight_down":[SHOTS-n,n]})
    return out


def infer(train, held, shift):
    t=np.array([row["weight_gap"] for row in train]); q=np.array([row["joint_word_counts_vacant_weight_up__singlet_weight_down"][1]/SHOTS for row in train])
    at=t[np.argmax(q)]
    e=minimize_scalar(lambda e: float(np.sum((q-probability(e,t,TRAIN_TIME,STRENGTH))**2)),
                      bounds=(at-.45,at+.45),method="bounded",options={"xatol":1e-10}).x
    p=probability(e,np.array([row["weight_gap"] for row in held]),HELD_TIME,STRENGTH)
    actual=np.array([row["joint_word_counts_vacant_weight_up__singlet_weight_down"][1]/SHOTS for row in held])
    assert np.all(abs(p-actual)<RADIUS)
    # For a Hamiltonian depending on the unknown linearly through a unit
    # projector, the transition probability is 2t-Lipschitz in that gap.
    # This mesh interval covers every fit compatible with the detector bands
    # in the registered search interval, even between sample grid points.
    mesh=np.linspace(10+shift,18+shift,16001)
    step=mesh[1]-mesh[0]
    ok=np.all(abs(probability(mesh[:,None],t[None,:],TRAIN_TIME,STRENGTH)-q) <= RADIUS + TRAIN_TIME*step,axis=1)
    keep=mesh[ok]
    ci=[float(keep[0]-step/2),float(keep[-1]+step/2)]
    assert ci[0] < e < ci[1]
    return {"blind_fitted_gap":float(e),"joint99_gap_enclosure_in_declared_scan_band":ci,
            "held_predictions":p.tolist(),"max_held_error":float(max(abs(p-actual)))}


def run():
    rng=np.random.default_rng(202612030451)
    chamber=survey()
    for ring in chamber["ring_controls"]:
        e0=ring["native_local_ring_energy"]
        shift=e0-5
        test=[]
        for letter,w,c in (("A",1,2),("B",2,2),("C",2,4/3)):
            e=e0+2*w+3*c
            tr=acquire(e,[(p,TRAIN_TIME) for p in TRAIN+shift],rng,STRENGTH)
            va=acquire(e,[(p,HELD_TIME) for p in HELD+shift],rng,STRENGTH)
            native=acquire(e,[(p,TRAIN_TIME) for p in TRAIN+shift],rng,0)
            fit=infer(tr,va,shift)
            assert abs(fit["blind_fitted_gap"]-e)<.01
            assert fit["joint99_gap_enclosure_in_declared_scan_band"][0] <= e <= fit["joint99_gap_enclosure_in_declared_scan_band"][1]
            test.append({"hidden_calibration_fixture":letter,"supplied_weak_and_colour_offsets":[w,c],
                         "threshold_under_control":e,"training":tr,"held":va,"stock_conserving_vacuum_control":native,**fit})
        for panel in test:
            assert not any(h["joint_word_counts_vacant_weight_up__singlet_weight_down"][1] for h in panel["stock_conserving_vacuum_control"])
        # A and C differ by one weak gap. Their total neutral comparator Hamiltonian
        # and every possible readout on each scanned subspace is equal.
        assert test[0]["threshold_under_control"]==test[2]["threshold_under_control"]
        ring["scan_controls"]=test
    return {"native_ledger":native_ledger(),"receiving_chamber":chamber,"copies_per_scan_point":SHOTS,
            "conditional_joint99_detector_probability_radius":RADIUS,"supplied_coupling_per_exchange":STRENGTH,
            "scope":"A native conservation obstruction and two added common-gauge-singlet work-to-stock thresholds. The latter give sensitivity controls for neutral thresholds, not a native source, a free charged one-particle pole or a proper time in seconds."}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    encoded=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if parser.parse_args().verify:
        assert encoded==OUT.read_text()
        print("Verified native selection rules, blind vacuum-threshold scans and all held detector points.")
    else:
        OUT.write_text(encoded)
