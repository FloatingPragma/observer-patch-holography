"""Direct tensor, tagged-path and observer checks, independent of the release calculator."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser.__main__ import turn_reader


DATA = json.loads((Path(__file__).parent / "results.json").read_text())
I = np.eye(3)
HOST = I/3


def test_scheduler_and_first_global_read():
    def active(pplus):
        out = Fraction(0)
        for aa, bb, ab in product(range(2), repeat=3):
            if aa + bb > 2*ab:
                p = Fraction(1)
                for bit, m in zip((aa,bb,ab), pplus, strict=True):
                    p *= m if bit else 1 - m
                out += p
        return out
    tri = Fraction(2,3)
    assert active((tri,tri,tri)) == Fraction(8,27)
    assert active((1,tri,tri)) == active((tri,1,tri)) == Fraction(1,3)
    independent = DATA["independent_history_one_booking"]
    for key, rows in DATA["independent_history_classical_exchanges"].items():
        assert abs(independent[key]["global_swap_plus_excess"] -
                   rows["1"]["global_swap_plus_excess"]) < 1e-12
        assert independent[key]["pair_correlation_share_of_normalized_excess"] == 0
    assert independent["coherent_half_exchange"]["pair_correlation_share_of_normalized_excess"] > .0039
    assert independent["catalogue_phase"]["pair_correlation_share_of_normalized_excess"] > .00032


def test_direct_three_port_hidden_histories_and_optimal_location():
    rho = turn_reader(candidate.port_vectors()[0], (0, 1))[0][:3,:3]
    start = np.kron(np.kron(rho, HOST), HOST)
    host = np.eye(27)/27
    perm = np.arange(27).reshape(3,3,3)
    tagged = np.zeros((3,27,27), complex)
    tagged[0] = start
    # Two genuinely unrecorded exchange coins and noncommuting material rotations.
    for (a,b), actual in (((0,1),(0,1)),((1,2),(1,5)),((0,1),(0,5))):
        k = candidate.seam_kraus(actual,np.sqrt(2))[0][:3,:3]
        matrices = [k if z in (a,b) else I for z in range(3)]
        unitary = np.kron(np.kron(matrices[0],matrices[1]),matrices[2])
        swap = np.eye(27)[perm.swapaxes(a,b).ravel()]
        out = np.zeros_like(tagged)
        for z,state in enumerate(tagged):
            moved = unitary @ state @ unitary.conj().T
            out[z] += .75*moved
            dest = b if z==a else a if z==b else z
            out[dest] += .25*swap @ moved @ swap.T
        tagged = out
    mats, axes, weights = [], [], np.trace(tagged,axis1=1,axis2=2).real
    for z in range(3):
        full = tagged[z].reshape((3,)*6)
        order = [z]+[i for i in range(3) if i!=z]
        viewed = full.transpose(order+[i+3 for i in order]).reshape(3,9,3,9)
        reduced = np.trace(viewed,axis1=1,axis2=3)
        factors = [reduced if p==z else HOST for p in range(3)]
        np.testing.assert_allclose(np.kron(np.kron(*factors[:2]),factors[2]),tagged[z],atol=1e-14)
        vals, vecs = np.linalg.eigh(reduced)
        mats.append(vals - weights[z]/3)
        axes.append(vecs)
    eigbasis = np.kron(np.kron(axes[0],axes[1]),axes[2])
    conditioned = [eigbasis.conj().T @ t @ eigbasis for t in tagged]
    for t in conditioned:
        np.testing.assert_allclose(t,np.diag(np.diag(t)),atol=1e-14)
    direct_location = np.max([np.diag(t).real for t in conditioned],axis=0).sum()
    reduced_location = sum(max(weights[p]+3*mats[p][x[p]] for p in range(3))
                           for x in product(range(3),repeat=3))/27
    reduced_distance = sum(3*abs(sum(mats[p][x[p]] for p in range(3)))
                           for x in product(range(3),repeat=3))/54
    assert abs(direct_location - reduced_location) < 1e-13
    assert abs(np.abs(np.linalg.eigvalsh(tagged.sum(axis=0)-host)).sum()/2 - reduced_distance) < 1e-13


def test_all_oriented_seams_and_stored_remote_receiver():
    edges = [(a,b) for a,b in candidate.LABELLING for a,b in ((a,b),(b,a))]
    ends = np.array(edges)
    a,b = ends.T
    rotations = np.stack([candidate.seam_kraus(e,np.sqrt(2))[0][:3,:3].real for e in edges])
    rates = np.array([Fraction(1,3) if 0 in e else Fraction(8,27) for e in edges],float)[:,None,None]
    source = turn_reader(candidate.port_vectors()[0], (0,1))[0][:3,:3].real
    for key,q in (("native",0),("quarter_unread",.25),("fair_unread",.5),("full_swap",1)):
        val = np.zeros((12,3,3))
        val[0] = source-HOST
        panels = DATA["independent_history_classical_exchanges"][key]
        for n in range(301):
            if str(n) in panels:
                panel = panels[str(n)]
                np.testing.assert_allclose(val,panel["port_deviation_matrices"],atol=6e-13)
                if panel["remote_receiver_host_and_source"] is not None:
                    no_donor, donor = panel["remote_receiver_host_and_source"]
                    assert abs(donor-no_donor-panel["optimal_source_vs_host_excluding_launch"]) < 2e-12
            # For a selected endpoint, turn its incoming mixture on either
            # native sign and sum the contributions of all oriented offers.
            out = val.copy()
            for target, other in ((a,b),(b,a)):
                mixed = (1-q)*val[target]+q*val[other]
                changed = (1-rates)*mixed+rates*(rotations@mixed@rotations.transpose(0,2,1))
                np.add.at(out,target,(changed-val[target])/60)
            val = out


def test_global_swap_is_product_of_local_signs_and_erasure_fails():
    source = turn_reader(candidate.port_vectors()[0], (0,1))[0][:3,:3]
    rho = np.kron(source,HOST)
    simple = np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    bell = I.ravel()/np.sqrt(3)
    pair = candidate.seam_kraus((0,1),np.sqrt(2))[0][:3,:3]
    local = np.kron(pair,pair)
    full = np.arange(81).reshape((3,)*4)
    left = np.eye(81)[full.swapaxes(0,2).ravel()]
    right = np.eye(81)[full.swapaxes(1,3).ravel()]
    parity = left @ right
    for gate in (np.eye(9),simple,(np.eye(9)+1j*simple)/np.sqrt(2),np.eye(9)-2*np.outer(bell,bell)):
        u = gate @ local
        after = u @ rho @ u.conj().T
        sign = np.trace(parity @ np.kron(after,after)).real
        assert abs(sign-1/3) < 1e-13
    erased = np.eye(9)/9
    assert abs(np.trace(parity @ np.kron(erased,erased)).real - 1/9) < 1e-13


def test_native_phase_square_separates_levels_and_150_booking_location_tie():
    # This tests the extra implication for the contrast-dependent reflection.
    r = candidate.seam_kraus((0,1),np.sqrt(2))[0][:3,:3]
    gamma = np.arccos((np.trace(r).real-1)/2)
    assert np.pi/4 < gamma < np.pi/3
    values = np.exp(2j*np.arange(-2,3)*gamma)
    assert min(abs(values[i]-values[j]) for i in range(5) for j in range(i)) > .6
    panel = DATA["independent_history_classical_exchanges"]["quarter_unread"]["150"]
    spectrum, chance = np.array(panel["port_deviation_eigenvalues"]), np.array(panel["routing_prior"])
    home_floor = chance[0] + 3*spectrum[0].min()
    highest_rival = np.max(chance[1:] + 3*spectrum[1:].max(axis=1))
    assert home_floor - highest_rival > .00404
