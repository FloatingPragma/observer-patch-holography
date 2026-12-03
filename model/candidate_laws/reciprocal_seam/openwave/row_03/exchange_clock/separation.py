"""Read a formation's relative separation alongside a calibrated material hand."""

import argparse
from fractions import Fraction
import json
from math import comb, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from model.executable_model.carrier import CELL_SEAMS
from .measure import evolve, generator
from ..release_clock import ARCHIVES, birth_density, cuts, verify_native_columns

OUT = Path(__file__).with_name("separation.json")
DELAYS = (0., pi/8, pi/4, pi/2, 2.3, pi, 3*pi/2, 2*pi, 3*pi, 4*pi)
SHOTS, SEED = 1 << 24, 2026120319


def orbital_lines(h, vector, adjacency):
    values,vectors = eigh(h/2)
    # Group equal eigenvalues before comparing matrix elements. This avoids
    # counting transitions between arbitrary basis vectors of one eigenspace.
    groups = []
    for index, v in enumerate(values):
        if groups and abs(values[groups[-1][0]]-v)<1e-9:
            groups[-1].append(index)
        else:
            groups.append([index])
    energies = [float(np.mean(values[indices])) for indices in groups]
    states = np.array([vectors[:,indices] @ (vectors[:,indices].T @ vector)
                       for indices in groups])
    dc = float(np.sum(states[:,adjacency]**2))
    lines = {}
    for i, ei in enumerate(energies):
        for j, ej in enumerate(energies[:i]):
            weight = float(2*states[i,adjacency]@states[j,adjacency])
            if abs(weight)<1e-13:
                continue
            frequency = ei-ej
            key = next((f for f in lines if abs(f-frequency)<1e-9), frequency)
            lines[key] = lines.get(key,0.)+weight
    return dc,[(f,c) for f,c in sorted(lines.items()) if abs(c)>1e-10]


def single_frequency_obstruction(h, initial, adjacency, initial_norm_sq=2):
    # h is 2H. The unnormalized strict singlet has squared norm two.
    # Expand the two sides of <s|exp(itH) P exp(-itH)|s> at t=0.
    powers = [initial.astype(object)]
    for _ in range(6):
        powers.append(h@powers[-1])
    derivatives = []
    for degree in (2,4,6):
        moment = sum((-1)**(degree//2+j)*comb(degree,j)*
                     (powers[j][adjacency]@powers[degree-j][adjacency])
                     for j in range(degree+1))
        derivatives.append(Fraction(moment, initial_norm_sq * 2**degree))
    p2,p4,p6 = derivatives
    difference = p2*p6-p4*p4
    assert difference != 0, "One sinusoid has no derivative discrepancy"
    return {"second_fourth_and_sixth_derivatives":list(map(str,derivatives)),
            "second_times_sixth_minus_fourth_squared":str(difference)}


def run():
    verify_native_columns()
    owners,birth,loads,later = cuts(2)
    assert owners==(166,167) and loads==(2,0) and len(later)==4
    n = 12
    edges = set(tuple(sorted(e)) for e in CELL_SEAMS)
    words,reverse,h = generator(n,sorted(edges))
    a,b = min(edges)
    center = words.index((a,b))
    reverse_center = words.index((b,a))
    vector = np.zeros(len(words))
    vector[[center,reverse_center]] = [1/sqrt(2),-1/sqrt(2)]
    np.testing.assert_allclose(np.outer(vector[[center,reverse_center]],
                                        vector[[center,reverse_center]]),
                               np.asarray(birth_density(loads),float)[1:3,1:3],atol=1e-14)
    adjacent = np.array([tuple(sorted(w)) in edges for w in words])
    initial = np.rint(sqrt(2)*vector).astype(int)
    obstruction = single_frequency_obstruction(h,initial,adjacent)
    states = evolve(h,vector,np.asarray(DELAYS))
    np.testing.assert_allclose(states[:,reverse],-states,rtol=0,atol=2e-12)
    # The local readers are vacant/upper/lower Z at every port. The compared
    # pattern identifies the two sites and their opposite signs on each start.
    probabilities = np.abs(states)**2
    p_adj = probabilities[:,adjacent].sum(axis=1)
    dc,lines = orbital_lines(h,vector,adjacent)
    assert len(lines)>1 and sum(abs(weight) for _,weight in lines)>.001
    prediction = np.array([dc+sum(t*np.cos(f*u) for f,t in lines) for u in DELAYS])
    np.testing.assert_allclose(prediction,p_adj,atol=5e-12,rtol=0)

    # An independent observer's standard 12-port hand is a distinct tensor
    # factor. Use its registered port-zero sine and cosine calibration, and
    # jointly count the hand click and both stock locations on each start.
    omega = (5-sqrt(5))/2
    all_stats = []
    rng = np.random.default_rng(SEED)
    radius = sqrt(log(2*6*len(DELAYS)/.01)/(2*SHOTS))
    for u,p,adj in zip(DELAYS,probabilities,p_adj,strict=True):
        p = p/p.sum()
        readings = {}
        for setting,quadrature in (("cosine_hand",np.cos),("sine_hand",np.sin)):
            hand = 1/6 + quadrature(omega*u)/(4*sqrt(3))
            counts = rng.multinomial(SHOTS,np.outer(p,[1-hand,hand]).ravel()).reshape(-1,2)
            assert counts.sum()==SHOTS
            rec = float(counts[adjacent].sum()/SHOTS)
            assert abs(rec-adj)<radius and abs(counts[:,1].sum()/SHOTS-hand)<radius
            readings[setting] = {
                "location_and_hand_counts_miss_then_click":counts.tolist(),
                "both_adjacent_rate":rec,"hand_click_rate":float(counts[:,1].sum()/SHOTS)
            }
        all_stats.append({"assigned_exposure":u,"exact_adjacent_probability":round(float(adj),12),
                          "predicted_behaviors":readings})
    # A constant energy offset per conserved load generates a common phase;
    # exponentiate the shifted operator independently before comparing records.
    shifted = evolve(h+44*np.eye(len(h)),vector,np.asarray(DELAYS))
    np.testing.assert_allclose(np.abs(shifted)**2,probabilities,atol=2e-12,rtol=0)
    _,_,isolated = generator(2,[(0,1)])
    stay = evolve(isolated,vector[[center,reverse_center]],np.asarray(DELAYS))
    np.testing.assert_allclose(np.abs(stay)**2,.5,atol=2e-12,rtol=0)
    return {"archive_level":2,"archive_sha256":ARCHIVES[2],"strict_birth":owners,"birth_rank":birth,
            "start_ports":[a,b],"scope":"No component measurement at launch. Continuous one-cell aperture and "
            "concurrent independent booked hand are a commissioned comparison. These are exposure units.",
            "primary_post_formation_services":later,"primary_exact_pair_unchanged_at_completed_cuts":True,
            "location_count_order_upper_then_lower":words,"hand_known_angular_gap":omega,"shots_each":SHOTS,
            "simultaneous_99pct_count_halfwidth":radius,"seed":SEED,
            "adjacency_spectrum":{"constant":round(dc,12),"angular_frequency_and_cosine_weight":
                                  [[round(f,12),round(c,12)] for f,c in lines]},
            "exact_single_frequency_obstruction":obstruction,
            "validated_uniform_energy_shift_on_two_load_sector":22,"records":all_stats}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    output=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(output)
    else:
        assert OUT.read_text()==output,"Stored separation comparison differs"
    print("Row 3 recorded separation spectra checked")
