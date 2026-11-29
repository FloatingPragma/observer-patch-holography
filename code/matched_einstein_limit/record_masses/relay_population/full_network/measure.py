"""All exterior pairs of the unrestricted960-port native relay graph.

Distances are chosen with exactly ordered dyadic integer edge costs; finite
rational signatures then certify every release comparison without floating
sign tests. Native transmission rates and local count banks are upstream inputs.
"""

import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import dijkstra, shortest_path

from .. import material, measure as population, ruler
from . import clocks

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
DOSES = (0, 32, 480)
NAMES = ('unloaded', 'repaired', 'ordinary_match')


def setup():
    archive, stocks = material.masks_and_stocks()
    _, whole, _ = ruler.topology(archive)
    board = ruler.federation(1)
    layout = material.source.packing(board, archive['mode'], material.CHAINS)
    assert len(layout) == material.CHAINS
    assert [list(owners) for owners, _ in layout] == archive['source_owner_paths']
    marks = np.unique([e for _, seams in layout for e in seams])
    blank = shortest_path(whole.blank, directed=False, unweighted=True)
    assert np.isfinite(blank).all() and np.array_equal(blank, blank.astype(np.int16))
    clearance = blank[marks].min(0).astype(np.int16)
    exterior = np.flatnonzero(clearance >= 2)
    u, v = np.triu_indices(len(exterior), 1)
    return archive, stocks, board, whole, blank.astype(np.int16), clearance, exterior, exterior[u], exterior[v]


def exact_distances(whole, cost, diameter):
    """Return all-pair distances as small integers k,m with d=k+m*cost.

    The existing encoder proves ordering/equality for every0<=k<=diameter
    and0<=m<=8. A shortest positive route is simple, uses each paid edge at
    most once and costs no more than the all-blank route. Its k,m lie there.
    All Dijkstra sums/comparisons are integers below2^52.
    """
    scale, prices, grid = ruler.geometry.encode_lengths([cost]*8, diameter)
    assert len(set(prices)) == 1
    price = int(prices[0])
    descriptors = {}
    for k in range(diameter+1):
        for m in range(9):
            code = k*scale+m*price
            value = Q(k)+m*cost
            assert grid[code] == value
            descriptors[code] = (k, m)
    net = (whole.blank*scale).tolil()
    for a, b in whole.contacts:
        net[a, b] = net[b, a] = price
    raw = dijkstra(net.tocsr(), directed=False)
    assert np.array_equal(raw, raw.astype(np.int64))
    codes = np.array(sorted(grid), dtype=np.int64)
    ranks = np.searchsorted(codes, raw)
    assert np.array_equal(codes[ranks], raw)
    table = np.array([descriptors[int(code)] for code in codes], dtype=np.int16)
    return table[ranks, 0], table[ranks, 1], dict(scale=int(scale), paid_integer=price,
        candidate_lengths=len(grid), maximum_candidate_integer=max(grid),
        exact_integer_limit=2**52, blank_hop_domain=[0, diameter], paid_edge_use_domain=[0, 8])


def signatures(whole, k, m, U, V):
    """K=(A+B*c+C*c²)/(chord_k+chord_m*c)², exactly."""
    a = np.zeros(len(U), dtype=np.int64)
    b = a.copy()
    c = a.copy()
    for start, opposite in ((U, V), (V, U)):
        for j in range(whole.neighbors.shape[1]):
            target = whole.neighbors[start, j]
            use = target >= 0
            x = k[opposite[use], target[use]].astype(np.int64)
            y = m[opposite[use], target[use]].astype(np.int64)
            a[use] += x*x
            b[use] += 2*x*y
            c[use] += y*y
    x, y = k[U, V].astype(np.int64), m[U, V].astype(np.int64)
    degree = whole.degree[U]+whole.degree[V]
    return np.column_stack((a-degree*(1+x*x), b-2*degree*x*y, c-degree*y*y, x, y))


def field(signature, cost):
    a, b, c, x, y = map(int, signature)
    chord = Q(x)+y*cost
    assert chord > 0
    return (Q(a)+b*cost+c*cost*cost)/(chord*chord)


def length(k, m, cost, u, v):
    return Q(int(k[u, v]))+int(m[u, v])*cost


def compare(left, right, left_cost, right_cost):
    grouped, inverse, counts = np.unique(np.c_[left, right], axis=0, return_inverse=True, return_counts=True)
    changes = [field(row[:5], left_cost)-field(row[5:], right_cost) for row in grouped]
    signs = np.array([(v > 0)-(v < 0) for v in changes], dtype=np.int8)
    result = signs[inverse]
    return result, grouped, inverse, changes, dict(inward=int(counts[signs < 0].sum()),
        outward=int(counts[signs > 0].sum()), silent=int(counts[signs == 0].sum()),
        exact_signature_pairs=len(grouped))


def mean_certificate(changes, inverse, mask):
    """Rigorous uniform-pair mean, including every sign and silent pair.

    Each rational group value is floored/ceiled on a1e-18 grid before its
    integer multiplicity is applied. The mean enclosure has width<=1e-18;
    no floating summation or enormous common denominator is needed.
    """
    counts = np.bincount(inverse[mask], minlength=len(changes))
    n = int(counts.sum())
    assert n > 0
    scale = 10**18
    lower = upper = 0
    for value, count in zip(changes, counts, strict=True):
        quotient, remainder = divmod(value.numerator*scale, value.denominator)
        lower += int(count)*quotient
        upper += int(count)*(quotient+int(remainder != 0))
    lo, hi = Q(lower, scale*n), Q(upper, scale*n)
    assert lo <= hi and hi-lo <= Q(1, scale)
    return dict(pairs=n, grid_denominator=scale,
                floor_weighted_sum=str(lower), ceiling_weighted_sum=str(upper),
                exact_lower=str(lo), exact_upper=str(hi),
                outward_interval=[float(np.nextafter(float(lo), -np.inf)),
                                  float(np.nextafter(float(hi), np.inf))])


def examples(U, V, clearance, common, signs, inverse, changes):
    found = {}
    for sign, name in ((-1, 'inward'), (1, 'outward'), (0, 'silent')):
        ids = np.flatnonzero(signs == sign)
        if not len(ids):
            continue
        # Complete census is retained; this is descriptive example selection,
        # before any independent held timing bank is generated.
        i = max(ids, key=lambda j: (bool(common[j]), int(min(clearance[U[j]], clearance[V[j]])),
                                   abs(changes[inverse[j]]), -int(U[j]), -int(V[j])))
        found[name] = dict(pair=[int(U[i]), int(V[i])], pair_index=int(i),
                           clearance=int(min(clearance[U[i]], clearance[V[i]])),
                           common_initial_chord=bool(common[i]), exact_change=str(changes[inverse[i]]))
    return found


def bindings():
    source = material.source
    carrier = Path(ruler.federation.__code__.co_filename)
    modules = [material, population, ruler, ruler.geometry, ruler.relay, source,
               source.tidal, source.tidal.lab, source.tidal.lab.energy,
               source.tidal.lab.energy.pair, source.tidal.lab.energy.pair.stock,
               source.tidal.lab.energy.pair.stock.observations]
    paths = [Path(__file__), Path(clocks.__file__), HERE/'replay.py', HERE/'DESIGN.md', HERE.parent/'records.json', material.RELAY_RECORD,
             material.CLOCK_RECORD, carrier, carrier.parent/'carriers/FEDERATION_LEVEL1.npz']
    paths += [Path(module.__file__) for module in modules]
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def portable_inputs(archive, stocks, board, whole, old):
    words, priors, statistics = material.source.records()
    cells = material.source.tidal.lab.energy.pair.setup()[2]
    layout = material.source.packing(board, archive['mode'], material.CHAINS)
    return dict(schema='OPH relay all-network source/observer inputs1',
        stations=board.n, native_edges=[list(e) for e in board.seams],
        written_seams=[list(e) for _, seams in layout for e in seams],
        communicating_contacts=[list(e) for e in whole.contacts],
        source_owner_paths=archive['source_owner_paths'],
        source_words=words.tolist(), returned_joint_head_cells=list(map(int, cells)),
        source_priors={k:list(map(str, v)) for k, v in priors.items()},
        native_relay_tickets=material.source.tidal.fastest_relay().reshape(2, 11, 3, 3).tolist(),
        partial_head_labels=list(material.source.PARTIAL),
        native_source_moments={k:list(map(str, v)) for k, v in statistics.items()},
        two_head_reference=[list(map(str, v)) for v in material.head_reference()],
        ordinary_equivalent_singles=str(stocks['ordinary_match'][1]),
        local_banks=dict(local_shots=old['local_shots'], local_comparisons=old['local_comparisons'],
            ordinary_challenge=old['ordinary_challenge'], partial_head_calibration=old['partial_head_calibration'],
            inputs={name:old['arms'][name]['inputs'] for name in NAMES}),
        additions=list(DOSES), old_pair=[archive['start'], archive['probe']],
        protocol=dict(clock_unit='One native two-copy ordinary-bit attempt, including erasures; source acquisition/acknowledgement latency is not included.',
            fresh_source='An independent recorded source and uniformly mixed target pool are prepared at every attempt.',
            raw_source_role='The448-word lottery and native ticket table are declared source/gate inputs. No exterior target or force constant fixes them.',
            local_risk=clocks.LOCAL_RISK, exterior_clock_risk=clocks.RISK,
            completed_messages_per_candidate_route=clocks.N, stopping_time_applicability_cap_multiplier=clocks.CAP_MULTIPLIER),
        upstream_source_sha256=bindings())


def run(export=False):
    material.source.check_gate()
    archive, stocks, board, whole, blank, clearance, exterior, U, V = setup()
    diameter = int(blank.max())
    assert board.n == 960
    moments = {name: material.source_moments(stocks[name]) for name in NAMES}
    models, certificates, cache = {}, {}, {}
    for dose in DOSES:
        for name in NAMES:
            base, partial, _ = moments[name]
            rates = [p+b*dose/(4*board.n) for p, b in zip(base, partial, strict=True)]
            assert len(set(rates)) == 1 and 0 < rates[0] <= Q(1, 2)
            cost = 1/rates[0]
            if cost not in cache:
                print(f'Exact unrestricted distance table: dose{dose}, source{name}', flush=True)
                k, m, certificate = exact_distances(whole, cost, diameter)
                cache[cost] = (k, m, signatures(whole, k, m, U, V))
                certificates[str(cost)] = certificate
            models[dose, name] = (cost, *cache[cost])
    low = whole.blank.astype(float).tolil()
    for a, b in whole.contacts:
        low[a, b] = low[b, a] = 2
    cheap = dijkstra(low.tocsr(), directed=False).astype(np.int16)
    blind_distance = cheap == blank
    blind_release = blind_distance[U, V].copy()
    for start, opposite in ((U, V), (V, U)):
        for j in range(whole.neighbors.shape[1]):
            target = whole.neighbors[start, j]
            use = target >= 0
            blind_release[use] &= blind_distance[opposite[use], target[use]]
    reports = []
    pair_clearance = np.minimum(clearance[U], clearance[V])
    for dose in DOSES:
        for left, right in (('repaired', 'unloaded'), ('ordinary_match', 'unloaded'), ('repaired', 'ordinary_match')):
            cl, kl, ml, sl = models[dose, left]
            cr, kr, mr, sr = models[dose, right]
            signs, grouped, inverse, changes, counts = compare(sl, sr, cl, cr)
            common = np.fromiter((length(kl, ml, cl, u, v) == length(kr, mr, cr, u, v)
                                  for u, v in zip(U, V, strict=True)), dtype=bool, count=len(U))
            assert np.all(signs[blind_release] == 0)
            cohorts = {}
            for tag, mask in (('all_exterior_pairs', np.ones(len(U), bool)),
                              ('common_initial_chord', common),
                              ('not_universally_blind', ~blind_release)):
                cohorts[tag] = dict(pairs=int(mask.sum()), inward=int(np.sum(mask & (signs < 0))),
                                    outward=int(np.sum(mask & (signs > 0))), silent=int(np.sum(mask & (signs == 0))),
                                    uniform_pair_signed_mean=mean_certificate(changes, inverse, mask))
            clearance_bins = {}
            for c in np.unique(pair_clearance):
                mask = pair_clearance == c
                clearance_bins[str(int(c))] = dict(pairs=int(mask.sum()),
                    inward=int(np.sum(mask & (signs < 0))), outward=int(np.sum(mask & (signs > 0))),
                    silent=int(np.sum(mask & (signs == 0))),
                    uniform_pair_signed_mean=mean_certificate(changes, inverse, mask))
            reports.append(dict(dose=dose, left=left, right=right,
                                left_probability=str(1/cl), right_probability=str(1/cr),
                                distance_changed_pairs=int((~common).sum()), release=counts, cohorts=cohorts,
                                preexisting_minimum_clearance_bins=clearance_bins,
                                examples=examples(U, V, clearance, common, signs, inverse, changes)))
    # Equal paid-link rates imply identical transition kernels for every
    # adaptive route policy in this fresh-source one-bit instrument.
    assert models[0, 'repaired'][0] == models[0, 'ordinary_match'][0]
    assert all(r['release']['silent'] == len(U) for r in reports
               if r['dose'] == 0 and r['right'] == 'ordinary_match')
    old = json.loads((HERE.parent/'records.json').read_text())
    held_clocks = clocks.build(archive, whole, blank, reports, models, old)
    old_u, old_v = sorted((archive['start'], archive['probe']))
    old_index = int(np.flatnonzero((U == old_u) & (V == old_v))[0])
    assert blind_release[old_index]
    old_readings = {}
    for (dose, name), (cost, k, m, signature) in models.items():
        value = field(signature[old_index], cost)
        assert value == Q(8, 13)
        old_readings[f'{dose}/{name}'] = dict(chord=str(length(k, m, cost, old_u, old_v)), release=str(value))
    exported = portable_inputs(archive, stocks, board, whole, old)
    result = dict(scope='All960 native ports, all ordinary one-bit relay routes, all exterior pairs with blank clearance≥2; renewal source apparatus retained.',
        stations=board.n, exterior_stations=exterior.tolist(), exterior_pairs=len(U),
        written_source_owner_paths=archive['source_owner_paths'], communicating_contacts=[list(e) for e in whole.contacts],
        blank_diameter=diameter, exterior_clearance_counts={str(int(c)):int(np.sum(clearance[exterior] == c)) for c in np.unique(clearance[exterior])},
        universal_invisibility=dict(paid_edge_clock_lower_bound=2,
            all_unordered_station_distance_pairs=int(np.sum(np.triu(blind_distance, 1))),
            exterior_distance_pairs=int(blind_distance[U, V].sum()), exterior_release_pairs=int(blind_release.sum()),
            theorem='The all-two-clock network is a lower bound and the retained all-blank network is an upper bound. Equality sandwiches every admissible heterogeneous paid-link preparation with cost≥2. A release is invisible if its chord and every exterior-star cross range are in this domain.'),
        exact_zero_addition_degeneracy='Repair and ordinary matching have equal rates on all8 transmitting links. Every route-conditioned sequence of successes/erasures and every adaptive-policy record in the fresh-pool instrument has the same law on all960 ports.',
        exact_order_certificates=certificates, reports=reports,
        independent_clock_test=held_clocks,
        old_pair_control=dict(pair=[archive['start'], archive['probe']], source='The earlier8/13 pair is one member of the full census, not an all-exterior conclusion.'),
        old_pair_exact_all_preparations=old_readings,
        portable_inputs_sha256=hashlib.sha256((json.dumps(exported, indent=2, allow_nan=False)+'\n').encode()).hexdigest(),
        sha256=bindings())
    return (result, exported) if export else result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result, exported = run(export=True)
    dst = HERE/'results.json'
    if args.write:
        dst.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
        (HERE/'portable_inputs.json').write_text(json.dumps(exported, indent=2, allow_nan=False)+'\n')
    else:
        assert result == json.loads(dst.read_text()), 'Full-network replay differs'
        assert exported == json.loads((HERE/'portable_inputs.json').read_text()), 'Native source export differs'
    print(json.dumps(result, indent=2, allow_nan=False))
