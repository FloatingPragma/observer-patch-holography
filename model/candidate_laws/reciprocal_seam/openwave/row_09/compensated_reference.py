"""Can a charge-compensating coherent reference weigh the matched neutral daughter?"""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..row_02.defect_comparison.blind_spectroscopy.phase_access import port_pulses
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import LOADS, DOUBLE, VACANT, WEAK_UP, WEAK_DOWN

HERE = Path(__file__).resolve().parent


def compensated_commands():
    frames = [np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    pulses = port_pulses(frames)
    yield np.eye(2, dtype=complex)
    for _, weak in pulses.values():
        yield weak
    for left, right in permutations(range(12), 2):
        yield pulses[right, 1][1] @ pulses[left, 1][1]


def anchored_offsets(n):
    # Compare any two words in the same total-load and total-charge sector,
    # even when the current native contact menu cannot connect those words.
    groups = defaultdict(set)
    for word in product(range(7), repeat=n):
        key = (sum(LOADS[i] for i in word), sum(CHARGE_THIRDS[i] for i in word))
        groups[key].add(tuple(word.count(i) for i in range(7)))
    differences = set()
    for inventory in groups.values():
        first = min(inventory)
        differences.update(tuple(a-b for a,b in zip(counts,first)) for counts in inventory)
    anchor = [[int(j==s) for j in range(7)] for s in (VACANT,DOUBLE)]
    matrix = sp.Matrix([*anchor,*sorted(differences)])
    return {"words":7**n, "joint_sectors":len(groups), "constraint_rank":matrix.rank(),
            "remaining_dimension":len(matrix.nullspace()),
            "basis":[list(map(str,vec)) for vec in matrix.nullspace()]}


def route_columns(source,partner,receiver):
    links = [(source,partner),(source,receiver)]
    def swap(stocks,field,a,b):
        t = swap_term(stocks[a],stocks[b],field.read(a,b))
        field.apply_term(a,b,t)
        stocks[a],stocks[b] = t.left,t.right
    def word(stocks,field):
        return (stocks[receiver], stocks[partner], field.read(source,partner), field.read(source,receiver))
    groups = defaultdict(dict)
    swapped = {}
    for born in repair_terms(DOUBLE,VACANT):
        field = ElectricField(links)
        field.apply_term(source,partner,born)
        stocks = {source:born.left,partner:born.right,receiver:VACANT}
        swap(stocks,field,source,receiver)
        initial = word(stocks,field)
        groups[born.collar][initial] = complex(born.amplitude)
        # A three-booking swap via the now vacant source physically implements
        # the two-reference sign reversal. Both link records are retained.
        for a,b in [(receiver,source),(source,partner),(source,receiver)]:
            swap(stocks,field,a,b)
        swapped[initial] = word(stocks,field)
        # Return the tag to its birth site to read local joint signs there.
        swap(stocks,field,source,receiver)
        assert field.read(source,receiver)==0 and stocks[receiver]==VACANT
        assert field.read(source,partner)==CHARGE_THIRDS[stocks[source]]-CHARGE_THIRDS[DOUBLE]
    basis = sorted(swapped)
    assert [w[:2] for w in basis] == [(WEAK_UP,WEAK_DOWN),(WEAK_DOWN,WEAK_UP)]
    assert swapped == {basis[0]:basis[1],basis[1]:basis[0]}
    waves = np.array([[col[w] for w in basis] for col in groups.values()])
    assert np.allclose(waves.T @ waves.conj(),[[.5,-.5],[-.5,.5]])
    return [list(map(int,k)) for k in basis], waves


def read_opposite(waves, read_link=True):
    density = waves.T @ waves.conj()
    norm = np.trace(density).real
    assert abs(norm-1) < 1e-12
    return [float(norm/2-density[0,1].real) if read_link else .5, float(norm)]


def measure():
    r = json.loads((HERE/'shard-receiver.json').read_bytes())
    source,partner,neutral,receiver,_ = r['read']['matched']['offsets']
    assert neutral==source
    basis,waves = route_columns(source,partner,receiver)
    pulses = list(compensated_commands())
    neutral_share = [Fraction(1,1000),Fraction(1,2)]
    k = [Fraction(n)+Fraction(2*q,3) for n,q in zip(LOADS,CHARGE_THIRDS)]
    # Both positive assignments use the same vacancy and double anchors.
    # The calibrated electric current alone places no energy anchor on colour.
    base = [0,2,2,2,Fraction(1,2),Fraction(1,2),1]
    dictionaries = [[b+(eps-Fraction(1,2))*v for b,v in zip(base,k)] for eps in neutral_share]
    for energies,eps in zip(dictionaries,neutral_share):
        assert min(energies)>=0 and energies[WEAK_UP]==eps and energies[DOUBLE]==1 and energies[VACANT]==0
    offsets = defaultdict(set)
    for word in product(range(7),repeat=4):
        key = (sum(LOADS[i] for i in word),sum(CHARGE_THIRDS[i] for i in word))
        offsets[key].add(sum(dictionaries[0][i]-dictionaries[1][i] for i in word))
    assert all(len(values)==1 for values in offsets.values())
    # Allow the complete calibrated 157-command weak menu on the two
    # encoded words, including the compensating partner and link records.
    # This is an ideal comparison granted to the tester. A booked swap above
    # realizes its exact reversal element. General coherent rotations here
    # are not an extra native drive or a measurement from the archive.
    error, offdiagonal = 0., 0
    for turn in pulses:
        assert np.allclose(turn.conj().T @ turn,np.eye(2))
        offdiagonal += int(abs(turn[0,1])>1e-10)
        for exposure in (.25,1.,2.):
            for bias in (0.,np.pi/2,np.pi):
                readings = []
                for values in dictionaries:
                    energy = np.array([float(values[w[0]]+values[w[1]]) for w in basis])
                    # Supply a calibrated differential phase only on the
                    # receiver's lower stock; the other reference stays on.
                    phase = np.exp(-1j*(energy*exposure + np.array([0.,bias])))
                    probed = (waves @ turn.T)*phase
                    readings.extend(read_opposite(probed))
                error = max(error,abs(readings[0]-readings[2]),abs(readings[1]-readings[3]))
    assert error<1e-12
    probe = {}
    for name,phi in [('zero',0.),('quarter_turn',np.pi/2),('half_turn',np.pi)]:
        moved = waves * np.array([1., np.exp(-1j*phi)])
        probe[name] = {"joint_X_opposite":round(read_opposite(moved)[0],12),
                       "joint_Z_opposite":round(read_opposite(moved)[1],12),
                       "unread_link_X_opposite":round(read_opposite(moved,False)[0],12)}
    ranks = {n:anchored_offsets(n) for n in range(1,5)}
    assert ranks[4]["basis"]==[[str(-v) for v in k]]
    # Sensitivity control only: grant an independently fixed, zero-gap charge
    # supplier, and common-time coherent propagation with these energies.
    fixed_reference = {}
    for values,eps in zip(dictionaries,neutral_share):
        receiver_phase = np.exp(-1j*np.pi*np.array([float(values[w[0]]) for w in basis]))
        fixed_reference[str(eps)] = round(read_opposite(waves*receiver_phase)[0],12)
    return {"source":r['run'],"camera_sha256":r['camera_sha256'],"source_partner_receiver":[source,partner,receiver],
            "encoded_words_receiver_partner_birth_flux_outward_flux":basis,
            "closed_sector_census":ranks,"anchored_K_in_seven_stock_order":list(map(str,k)),
            "two_positive_energy_assignments":[list(map(str,row)) for row in dictionaries],
            "fixed_independent_zero_gap_reference_X_opposite_at_pi":fixed_reference,
            "matched_full_exchange_via_vacant_source":"exchanges the two encoded words; return restores the delivery seam",
            "coherent_controls":probe,"weak_commands":len(pulses),"charge_changing_weak_commands":offdiagonal,
            "clock_exposures":[.25,1.,2.],"bias_settings_radians":[0.,round(np.pi/2,12),round(np.pi,12)],
            "two_dictionary_comparisons":len(pulses)*3*3,"maximum_probability_difference":round(error,12)}


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify',action='store_true')
    args = ap.parse_args()
    result = json.loads(json.dumps(measure()))
    if args.verify:
        assert result==json.loads((HERE/'compensated-reference.json').read_bytes())
        print('Verified the coherent route, calibrated-command comparisons, phase controls and anchored-sector ranks.')
    else:
        print(json.dumps(result,indent=2))
