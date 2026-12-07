"""Compare two remote quadratures at an equal measured exchange-hand reading."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import factorial
from pathlib import Path

from .....electric import CHARGE_THIRDS, swap_term
from ...guard_reconstruction import reservoir as res
from ...guard_reconstruction import sphere_transfer as st


HERE = Path(__file__).resolve().parent
ORDER, WINDOW = 28, Q(1, 32)


def paths(start, at, excluded, limit):
    queue = deque([[start]])
    seen = {start} | set(excluded)
    while queue:
        path = queue.popleft()
        yield path
        if len(path) - 1 < limit:
            for v in sorted(at(path[-1])):
                if v not in seen:
                    seen.add(v)
                    queue.append([*path, v])


def generator(count, edges, vacancies):
    """Integer columns of twice the booked native generator."""
    words = list(combinations(range(count), vacancies))
    indices = {word: i for i, word in enumerate(words)}
    columns = []
    for i, word in enumerate(words):
        column = Counter()
        for a, b in edges:
            s = 0 if a in word else 4
            t = 0 if b in word else 4
            exchange = swap_term(s, t, 0)
            assert (exchange.left, exchange.right, exchange.flux, exchange.amplitude) == (t, s, 0, 1)
            assert CHARGE_THIRDS[s] == CHARGE_THIRDS[t] == 0
            target = tuple(sorted(set(word) ^ {a,b})) if s != t else word
            # Integer columns for 2H. The native single-vacancy load gap is one.
            column[i] += int(2*res.KAPPA)*(int(s == 4)-int(t == 4))**2 + 1
            column[indices[target]] -= 1
        columns.append(column)
    # Real symmetric generator and bounded observable give a commutator norm bound.
    assert all(columns[j][i] == amp for i, col in enumerate(columns) for j, amp in col.items())
    bound = max(sum(map(abs, col.values())) for col in columns)
    return words, indices, columns, bound


def apply(columns, vector):
    after = [0]*len(vector)
    for weight, column in zip(vector,columns,strict=True):
        for j,value in column.items():
            after[j] += value*weight
    return after


def hand_series(count, edges, source, order=ORDER):
    """Exact quadrature coefficients from the one- or two-vacancy native sector."""
    v, w = count-2, count-1
    words,indices,columns,bound = generator(count,edges,1 if source is None else 2)
    orientation_pairs = [(i, indices[tuple(sorted((set(word)-{v})|{w}))])
                         for i, word in enumerate(words) if v in word and w not in word]
    def index(station):
        return indices[(station,) if source is None else tuple(sorted((source, station)))]
    readings = []
    for coherent in (False, True):
        vector = [0]*len(words)
        vector[index(v)] = 1
        vector[index(w)] = int(coherent)
        powers = [vector]
        for _ in range(order):
            powers.append(apply(columns,powers[-1]))
        coeff = [Q(0)]*(order+1)
        for n in range(1, order+1, 2):
            for a in range(n+1):
                b = n-a
                phase = 1 if (a-b)%4 == 1 else -1
                moment = sum(powers[a][l]*powers[b][r] for l,r in orientation_pairs)
                coeff[n] += Q(2*phase*moment, (1+coherent)*2**n*factorial(a)*factorial(b))
        readings.append(coeff)
    return readings, bound


def evaluate(coeff, t):
    value = Q(0)
    for c in reversed(coeff):
        value = c + t*value
    return value


def equal_mark(arm_a, arm_b):
    # Uniform remainders for the real-time commutator series (unitary on the real axis).
    t, window = Q(1,64), WINDOW
    (x_a,q_a), norm_a = arm_a
    (x_b,q_b), norm_b = arm_b
    norm = max(norm_a,norm_b)
    eps = (norm*window)**(ORDER+1)/factorial(ORDER+1)
    derivative_error = norm*(norm*window)**ORDER/factorial(ORDER)
    lower = min(c[1]-sum(n*abs(c[n])*window**(n-1) for n in range(2,ORDER+1))
                for c in (x_a,x_b))-derivative_error
    assert lower > Q(9,10)
    target = evaluate(x_a,t)
    lo, hi = Q(0), window
    assert evaluate(x_b,lo)+2*eps < target < evaluate(x_b,hi)-2*eps
    # Tighten only on comparisons with disjoint quadrature enclosures.
    for _ in range(44):
        mid = (lo+hi)/2
        d = evaluate(x_b,mid)-target
        if d > 2*eps:
            hi = mid
        elif d < -2*eps:
            lo = mid
        else:
            break
    centre = evaluate(q_a,t)-evaluate(q_b,(lo+hi)/2)
    error = 2*eps+norm*(hi-lo)/2
    assert error < Q(1,10**10) and abs(centre)>error
    # Round the lower limit outward (also for a negative numerator).
    scale = 10**12
    outward = lambda l,r: [str(Q((l*scale).__floor__(),scale)),str(Q((r*scale).__ceil__(),scale))]
    return dict(first_hand_reading=outward(target-eps,target+eps),
                other_arm_equal_mark_exposure=outward(lo,hi),
                symmetric_hand_difference_at_equal_mark=outward(centre-error,centre+error),
                uniform_first_hand_slope_lower_bound="9/10", exposure_domain="0..1/32")


def sharp_coincidence(station):
    """The far hand owner starts vacant. Both hand owners read vacancy at the finish."""
    count = len(station)
    d, far = count-2,count-1
    edges = list(zip(range(count-1),range(1,count)))
    words,indices,columns,bound = generator(count,edges,2)
    vector = [int(pair == (0,far)) for pair in words]
    target = indices[(d,far)]
    t, order = Q(1,4),52
    quadratures = [Q(0),Q(0)]
    for n in range(order+1):
        if n <= d:
            assert vector[target] == ((-1)**d if n == d else 0)
        quadratures[n%2] += (-1)**((n+1)//2)*vector[target]*(t/2)**n/factorial(n)
        vector = apply(columns,vector)
    prob = sum(a*a for a in quadratures)
    amplitude_error = (bound*t/2)**(order+1)/factorial(order+1)
    error = amplitude_error*(2+amplitude_error)
    assert 0 < error < prob and prob+error < 1
    scale = 10**15
    limits = [str(Q(((prob-error)*scale).__floor__(),scale)),str(Q(((prob+error)*scale).__ceil__(),scale))]
    assert Q(limits[0])>0
    return dict(first_probability_order=2*d, first_coefficient=str(Q(1,4**d*factorial(d)**2)),
                completed_reference_phase_radians="1/4", probability_bounds=limits,
                other_sources_probability="0 (at every exposure in the one-vacancy booking)")


def relative_cubic(series):
    (x,q),_ = series
    assert x[0] == q[0] == x[2] == q[2] == 0 and x[1] == 1
    # For x=t+a t^3+O(t^5), the measured-hand parametrization is t=x-a x^3+O(x^5).
    return q[3]-q[1]*x[3]


def chamber(at, reservoirs, excluded, symmetric=False):
    p = next(p for p in paths(reservoirs[0],at,excluded | {reservoirs[2]},8)
             if p[-1] == reservoirs[1])
    avoid = set(reservoirs) | set(at(p[0])) | set(at(p[-1]))
    for i, joint in enumerate(p[1:-1],1):
        if (2*i == len(p)-1) != symmetric:
            continue
        for spur in paths(joint,at,excluded | set(p),2):
            if len(spur) == 3 and not set(spur[-2:]) & avoid:
                nodes = [*p,*spur[1:]]
                edges = [(i,i+1) for i in range(len(p)-1)]+[(i,len(p)),(len(p),len(p)+1)]
                return nodes,edges
    raise ValueError("No clean two-reservoir comparison chamber")


def compare(cut, archive, source, arms):
    row = st.small_rows(archive,cut)[1] if cut == "level2" else st.mounted_rows(archive,cut)
    at = st.services(row)
    donors = source["charge_matched_reference"]["positive_charge_owners"]
    excluded = set(source["roles"]+donors)
    schedule = st.booking(source["roles"])
    reservoirs = [item["reservoir"] for item in arms]
    nodes, edges = chamber(at,reservoirs,excluded)
    ends = [0,len(nodes)-3]
    assert [nodes[i] for i in ends] == reservoirs[:2]
    # Each station also tests a two-hop reporter outside every reservoir's immediate contacts.
    avoid = set(reservoirs) | set.union(*(set(at(r)) for r in reservoirs))
    stations = []
    for u in reservoirs:
        stations.append(next(p for p in paths(u,at,excluded|set(reservoirs),4)
                             if len(p)>=4 and not set(p[-2:])&avoid))
    apparatus_sites = set(nodes) | set.union(*(set(p) for p in stations))
    if cut == "level2":
        symmetric_nodes, symmetric_edges = chamber(at,reservoirs,excluded,symmetric=True)
        apparatus_sites.update(symmetric_nodes)
    # A distinct, simultaneously commissioned reference pair has its own native
    # exchange hand. Its local initial condition and all active couplings factor.
    forbidden = apparatus_sites | excluded | avoid
    reference = next(p[-2:] for p in paths(nodes[-1],at,excluded,9)
                     if len(p)>2 and not set(p[-2:]) & forbidden)
    apparatus_sites.update(reference)
    assert reference[1] in at(reference[0])
    _,_,ref_columns,_ = generator(2,[(0,1)],1)
    assert ref_columns == [Counter({0:17,1:-1}),Counter({0:-1,1:17})]
    assert not apparatus_sites & excluded
    for a,b in edges:
        assert nodes[b] in at(nodes[a])
    for s in nodes[-2:]:
        assert all(s != r and s not in at(r) for r in reservoirs)
    full_energies = []
    for signs in product(range(2),repeat=2):
        signatures = []
        budgets = []
        for u in reservoirs:
            wave = res.opening(schedule,donors,at,signs,u)
            stripped = {}
            for (stocks,field,collars), amp in wave.items():
                stock = dict(stocks)
                assert all(stock.get(s,4) == (0 if s==u else 4) for s in apparatus_sites)
                stock.pop(u)
                stripped[res.seal(stock,dict(field),collars)] = amp
            assert len(stripped) == len(wave) == 16
            signatures.append(stripped)
            budgets.append(sum(res.energy(wave,at).values()))
        assert signatures[0] == signatures[1] == signatures[2]
        assert [b-budgets[0] for b in budgets] == [0,Q(17,2),17]
        full_energies.append(budgets)
    theory = [hand_series(len(nodes),edges,s) for s in ends]
    a,b = theory
    gap = relative_cubic(a)-relative_cubic(b)
    assert abs(gap) == Q(17,24)
    assert a[0][0][:5] == b[0][0][:5] and a[0][1][1] == b[0][1][1] == Q(17,2)
    timing = equal_mark(a,b)
    assert all(Q(value)*gap > 0 for value in timing["symmetric_hand_difference_at_equal_mark"])
    # Cut the single edge from the comparison chambers to the two hand sites.
    bridge, hand_link = edges[-2:]
    parked = [hand_series(len(nodes),edges[:-2]+[hand_link],s,order=7) for s in ends]
    assert parked[0][0] == parked[1][0]
    pair = dict(nodes=nodes,booked_edges=[[nodes[a],nodes[b]] for a,b in edges],
                native_service_ranks=[at(nodes[a])[nodes[b]] for a,b in edges],
                initial_full_source_energy_relative_to_first=[str(b-full_energies[0][0]) for b in full_energies[0]],
                sharp_hand_slope="1", symmetric_hand_slope="17/2",
                cubic_in_sharp_hand=[str(relative_cubic(v)) for v in theory],
                cubic_difference_first_minus_second=str(gap), finite_comparison=timing,
                disconnected_edge=[nodes[i] for i in bridge])
    if cut == "level2":
        # The booked path reflection fixes both hand sites and interchanges the sources.
        n = len(symmetric_nodes)-2
        perm = [*reversed(range(n)), n,n+1]
        original = {tuple(sorted(e)) for e in symmetric_edges}
        assert {tuple(sorted((perm[i],perm[j]))) for i,j in symmetric_edges} == original
        controls = [hand_series(n+2,symmetric_edges,s,order=7)[0] for s in (0,n-1)]
        assert controls[0] == controls[1]
        pair["exact_reflection_null"] = dict(nodes=symmetric_nodes, permutation=perm,
                                             booked_edges=[[symmetric_nodes[i],symmetric_nodes[j]] for i,j in symmetric_edges])
    # In each independently booked linear chamber the other source preparations
    # leave its reservoir full. All detector sites avoid all three native stars.
    records = []
    for i, station in enumerate(stations):
        assert not set(station[1:]) & set(reservoirs)
        straight = list(zip(range(len(station)-1), range(1,len(station))))
        vacant, single = [hand_series(len(station),straight,s) for s in (0,None)]
        (x_v,q_v), _ = vacant
        (x_s,q_s), _ = single
        k = next(n for n in range(ORDER+1) if q_v[n] != q_s[n])
        assert x_v[:k+1] == x_s[:k+1] and x_v[1] == 1
        # At the first unequal order the unit-slope inverse leaves the difference unchanged.
        delta = q_v[k]-q_s[k]
        timing = equal_mark(vacant,single)
        assert all(Q(value)*delta>0 for value in timing["symmetric_hand_difference_at_equal_mark"])
        records.append(dict(path=station, service_ranks=[at(x)[y] for x,y in zip(station,station[1:])],
                            first_distinguishing_order=k, coefficient_relative_to_full=str(delta),
                            coefficient_by_source_relative_to_full=[str(delta if i==j else 0) for j in range(3)],
                            finite_vacant_minus_single=timing, sharp_two_vacancy_coincidence=sharp_coincidence(station)))
    return dict(reference_pair=reference, reference_booking_rank=at(reference[0])[reference[1]],
                joint_pair=pair, separate_three_stations=records)


def run(archive):
    receipts = {p.name: p.read_bytes() for p in (st.HERE/"joint-exterior.json",st.HERE/"sphere-transfer.json")}
    joint = json.loads(receipts["joint-exterior.json"])
    transfer = json.loads(receipts["sphere-transfer.json"])
    runs = {}
    for cut in ("level2",3000,7904):
        level = "level2" if cut=="level2" else "level202"
        source = (next(s for s in transfer["small_spheres"][level]["sources"] if s["roles"][2]==304)
                  if cut=="level2" else transfer[level])
        runs[str(cut)] = compare(cut,archive,source,joint[level]["material"]["reservoirs"])
    assert runs["3000"] == runs["7904"]
    return dict(release=joint["release"],run_manifest_sha256=joint["manifests"],
                input_receipt_sha256={k:sha256(v).hexdigest() for k,v in receipts.items()},
                native=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,default=st.DEFAULT)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions for the clock comparison")
    data = json.dumps(run(args.archive),indent=2)+"\n"
    out = HERE/"remote-result.json"
    if args.write:
        out.write_text(data)
    elif out.read_text() != data:
        raise SystemExit("Remote clock receipts differ")
    print("Verified remote material readings at equal measured exchange-hand marks on three cuts.")
