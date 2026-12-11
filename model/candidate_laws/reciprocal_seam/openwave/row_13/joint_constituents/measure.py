"""One joint charge/colour flag followed by the original singlet-line filter."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags
from scipy.stats import beta

from ...row_14.neutral_singlet_profile import measure as profile

HERE = Path(__file__).resolve().parent
COLOURS = sorted(set(permutations((1,1,2,2,3,3))))
N = 1 << 20
# Six stochastic banks and six deterministic calibration readings across both branches.
FAMILY = 12
REGIONS = (slice(0,3), slice(3,5), slice(5,8))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def odd_three():
    """Project against three independently read pair swaps in the six sorted colour positions."""
    indices = {word: i for i, word in enumerate(COLOURS)}
    projection = np.eye(len(indices))
    for pair in (0,2,4):
        moved = []
        for word in COLOURS:
            swapped = list(word)
            swapped[pair], swapped[pair+1] = swapped[pair+1], swapped[pair]
            moved.append(indices[tuple(swapped)])
        projection = (projection-projection[moved])/2
    require(np.array_equal(projection @ projection, projection), 'Invalid joint colour flag')
    return projection


def bank(label, probability, offered=N):
    # Fix the numerical grid before independent binomial draws, and include its error.
    p = round(float(probability)*2**40)/2**40
    require(0 <= p <= 1 and offered > 0, 'Invalid detector bank')
    seed = int.from_bytes(sha256(('oph.joint.constituents.v1/'+label).encode()).digest()[:16], 'big')
    accepted = int(np.random.default_rng(seed).binomial(offered, p))
    tail = .01/(2*FAMILY)
    low = beta.ppf(tail, accepted, offered-accepted+1) if accepted else 0
    high = beta.ppf(1-tail, accepted+1, offered-accepted) if accepted < offered else 1
    bounds = [floor(1e6*max(0,low-1e-9)), ceil(1e6*min(1,high+1e-9))]
    return {'offered':offered, 'accepted':accepted, 'refused':offered-accepted,
            'probability_millionths':round(p*1e6), 'simultaneous_99_millionths':bounds}


def arm(name, fixture, odd):
    charged = name == 'charged'
    charge, flux, frames, matchings, placements, lift, integer_basis, exchange = profile.make_registers(charged)
    operator = 9*exchange + diags((flux**2).sum(axis=1), dtype=int)
    energies, states = eigh((lift.T @ operator @ lift).toarray()/18, subset_by_index=[0,1])
    ground = lift @ states[:,0]
    cutoff = 1.7 if charged else 2.0
    require(energies[0] < cutoff < energies[1] and np.linalg.norm(operator @ ground/18 - energies[0]*ground)<1e-11, 'Wrong filtered line')
    # A region's charge is its two outward electric readings in a common orientation.
    # The charged arm includes the external compensating stock and the specified closure flux.
    total = 3 if charged else 0
    cuts = np.stack((flux[:,2], flux[:,4]-flux[:,2], total-flux[:,4]), axis=1)
    require(np.array_equal(cuts, np.column_stack([charge[:,s].sum(axis=1) for s in REGIONS])), 'Electric and material cuts disagree')
    patterns = [[2,2,-1],[-1,2,2]] if charged else [[-1,2,-1]]
    good = np.any([np.all(cuts==pattern,axis=1) for pattern in patterns],axis=0)
    by_placement = good.reshape(len(placements),-1)
    require(np.all(by_placement == by_placement[:,:1]), 'Charge read resolved a colour')
    mask = by_placement[:,0]
    for i, weak in enumerate(placements):
        positions = [site for site in range(8) if site not in weak]
        two_in_each = all(len(set(positions) & set(range(8)[s])) == 2 for s in REGIONS)
        require(mask[i] == two_in_each, 'Wrong local partner count')
    source = ground.reshape(len(placements), len(COLOURS))
    selected = np.zeros_like(source)
    selected[mask] = source[mask] @ odd
    charge_rate = float(np.sum(source[mask]**2))
    flag_rate = float(np.sum(selected**2))
    # Reapply the line filter after a single coarse yes/no flag. Recording which weak
    # position or accepted charge pattern occurred on the copy would change this test.
    return_rate = float(abs(np.vdot(source,selected))**2/flag_rate)
    matching = ((0,1),(2,3),(4,5))
    col = next(i for i, m in enumerate(matchings) if tuple(map(tuple,m)) == matching)
    tag = frames[:,col]
    independent_probability = float(np.sum((source[mask] @ tag)**2)/(tag @ tag))
    require(abs(independent_probability-flag_rate)<1e-12 and abs(return_rate-flag_rate)<1e-12, 'Independent singlet contraction differs')
    # Permit all fifteen nonlocal pairings separately at every weak placement.
    # Reuse the published integer inertia certificate for the same line and cutoff.
    # Scaling the trial ray gives the integer approximation one extra digit.
    # The certificate divides by its squared norm, including in the residual.
    adaptive = profile.certify_pair_bound(10*ground, operator, integer_basis, frames,
                                          (17,10) if charged else (2,1), energies[0])
    joint = bank(name+'/combined', flag_rate)
    # At fixed qualifying weak positions the grouped determinant has unit colour return.
    # Six identical colours have zero odd component already on the first pair.
    red = profile.swap_term(1,1,0)
    require((red.left,red.right,red.flux) == (1,1,0), 'All-red exchange changed the reference')
    all_red_odd = abs((1-red.amplitude)/2)**2
    controls = {'grouped_determinant':bank(name+'/grouped', np.linalg.norm(odd @ tag)**2/(tag @ tag)),
                'all_red':bank(name+'/red', all_red_odd),
                'line_without_intermediate_read':bank(name+'/repeat', abs(np.vdot(ground,ground))**2)}
    return {'line_filter_cutoff':cutoff, 'first_two_energies_millionths':[round(v*1e6) for v in energies],
            'source_filter_counts_from_original_run':fixture['matched_stock_work']['branches'][name]['filter_acceptance']['counts'],
            'accepted_charge_patterns_thirds':patterns, 'qualifying_weak_placements':int(mask.sum()), 'all_weak_placements':len(mask),
            'matching_choices_per_placement':len(matchings), 'best_weak_conditioned_matching_millionths':adaptive,
            'charge_only':bank(name+'/charges', charge_rate), 'charge_and_three_odd_pairs':joint,
            'same_line_after_combined_flag':bank(name+'/return', return_rate, joint['accepted']), 'controls':controls}


def acquire(archive):
    gates = profile.enrol(archive)
    data = (profile.HERE/'readings.json').read_bytes()
    fixture = json.loads(data)
    require(fixture['manifest_sha256'] == profile.rings.MANIFEST and fixture['observers']==list(profile.SOURCE), 'Profile source differs')
    odd = odd_three()
    return {'release':fixture['release'], 'run':'level202-r7904', 'manifest_sha256':fixture['manifest_sha256'],
            'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
            'matching_protocol_sha256':sha256((HERE/'MATCHING.md').read_bytes()).hexdigest(), 'profile_sha256':sha256(data).hexdigest(),
            'apertures':[list(profile.SOURCE[s]) for s in REGIONS], 'enrolled_internal_gates':gates,
            'trials_per_starting_bank':N, 'interval_family':FAMILY,
            'arms':{name:arm(name,fixture,odd) for name in ('neutral','charged')}}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path)
    cli.add_argument('--write', action='store_true')
    args = cli.parse_args()
    result = acquire(args.archive)
    path = HERE/'readings.json'
    if args.write:
        path.write_text(json.dumps(result, indent=2)+'\n')
    else:
        require(result == json.loads(path.read_bytes()), 'Deposited detector banks differ')
    for name,a in result['arms'].items():
        print(name, {k:v for k,v in a.items() if k in ('charge_only','charge_and_three_odd_pairs','same_line_after_combined_flag')})
