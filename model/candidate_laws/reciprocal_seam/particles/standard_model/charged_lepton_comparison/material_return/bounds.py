"""Outward interval comparisons of address pulse exposures and the independent clock lines."""
from itertools import combinations, permutations, product
from fractions import Fraction
import math

import mpmath as mp

from ..measure import ERRORS, MASSES


iv = mp.iv
iv.dps = 36


def rational(q):
    return iv.mpf(int(q.numerator)) / int(q.denominator)


def endpoints(x):
    return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(x.b), math.inf)]


def unit(angle):
    return iv.mpc(iv.cos(angle), iv.sin(angle))


def root_weights(x, y):
    """Squared Fourier amplitudes from two exact one-contact exposures."""
    a, c = (1+unit(-x))/2, (1+unit(-y))/2
    transfer = (1-a)*unit(-8*y)
    v = (a, transfer*c, transfer*(1-c))
    omega, bar = [iv.mpc(iv.mpf(-1)/2, sign*iv.sqrt(3)/2) for sign in (1,-1)]
    weights = []
    for phases in ((1,1,1), (1,bar,omega), (1,omega,bar)):
        z = sum(h*w for h,w in zip(phases, v, strict=True))
        weights.append((z.real**2+z.imag**2)/3)
    return weights


def separated(x,y):
    return x.b < y.a or y.b < x.a


def possible(weights, boxes):
    return any(all(not separated(w,b) for w,b in zip(weights,order,strict=True))
               for order in permutations(boxes))


def prove(fit, open_lines):
    masses = [rational(m) + iv.mpf([-1,1])*rational(e) for m,e in zip(MASSES,ERRORS,strict=True)]
    roots = list(map(iv.sqrt,masses))
    required = [x/sum(roots) for x in roots]
    assert all(separated(x,iv.mpf(1)/3) for x in required)
    # Period one in turns, since the contact energies are 0, 8, 9.
    def exclude_curve(durations):
        queue = [(0,0)]
        rejected, depth = 0, 0
        while queue:
            n,i = queue.pop()
            angle = 2*iv.pi*iv.mpf([i,i+1])/2**n
            if possible(root_weights(*durations(angle)), required):
                if n >= 24:
                    raise ValueError("Unresolved exposure interval")
                queue.extend([(n+1,2*i),(n+1,2*i+1)])
            else:
                rejected += 1
                depth = max(depth,n)
        return dict(rejected_intervals=rejected,max_depth=depth)
    common = exclude_curve(lambda angle:(angle,angle))
    one_free = []
    for i in range(12):
        fixed = i*iv.pi/6
        one_free.append(dict(fixed_in_pi_over_six=i,
                             first_fixed=exclude_curve(lambda angle:(fixed,angle)),
                             second_fixed=exclude_curve(lambda angle:(angle,fixed))))
    discrete_matches = []
    for i,j in product(range(12),repeat=2):
        if possible(root_weights(i*iv.pi/6,j*iv.pi/6),required):
            discrete_matches.append([i,j])
    assert not discrete_matches
    rec = root_weights(*(iv.mpf(v) for v in fit))
    implied = [(x/rec[0])**2 for x in rec]
    tolerance = iv.mpf([-1,1])*iv.mpf("1e-11")
    perturbed = root_weights(*(iv.mpf(v)+tolerance for v in fit))
    with_tolerance = [(x/perturbed[0])**2 for x in perturbed]
    for i in (1,2):
        lab = masses[i]/masses[0]
        for result in (implied[i],with_tolerance[i]):
            assert lab.a < result.a and result.b < lab.b

    def fraction(x):
        a,b,c = x
        return (b-a)/(c-a)

    lines = [iv.mpf(40), (85-iv.sqrt(5))/2, iv.mpf(43), (85+iv.sqrt(5))/2]
    fractions = [fraction(triplet) for triplet in combinations(lines,3)]
    signed = []
    for signs in product((-1,1), repeat=3):
        # The lab intervals are narrow enough that all signed orderings are strict.
        ordered = sorted((s*x for s,x in zip(signs,roots,strict=True)),key=lambda x:float(x.a))
        assert all(x.b < y.a for x,y in zip(ordered,ordered[1:]))
        gap = fraction(ordered)
        assert all(separated(gap,f) for f in fractions)
        signed.append(dict(signs=signs, gap_fraction=endpoints(gap)))
    direct = fraction(masses)
    assert all(separated(direct,f) and separated(1-direct,f) for f in fractions)
    enclosing = [iv.mpf([rational(Fraction(a)).a,rational(Fraction(b)).b]) for a,b in open_lines]
    open_fractions = [(indices,fraction([enclosing[i] for i in indices]))
                      for indices in combinations(range(len(enclosing)),3)]
    def closest(targets):
        gaps = []
        for target in targets:
            for indices,f in open_fractions:
                assert separated(f,target)
                gap = f.a-target.b if f.a>target.b else target.a-f.b
                gaps.append((endpoints(gap)[0],indices,endpoints(f)))
        lower, indices, interval = min(gaps)
        return dict(minimum_separation_lower_bound=lower,nearest_indices=indices,
                    model_gap_fraction=interval)
    signed_targets = [iv.mpf(row["gap_fraction"]) for row in signed]
    open_checks = dict(distinct_line_triples=len(open_fractions),
                       direct_energy=closest([direct]), reversed_energy_axis=closest([1-direct]),
                       positive_square_roots=closest([fraction(roots)]),
                       all_signed_square_roots=closest(signed_targets))
    return dict(required_root_fractions=[endpoints(x) for x in required],
                equal_duration_full_period=common,one_independently_fixed_duration=one_free,
                independent_pi_over_six_duration_pairs=144, discrete_matches=discrete_matches,
                squared_ratios_at_printed_fit=[endpoints(x) for x in implied],
                squared_ratios_with_independent_1e_minus_11_radian_errors=[endpoints(x) for x in with_tolerance],
                level_triplet_gap_fractions=[endpoints(x) for x in fractions],
                lab_energy_gap_fraction=endpoints(direct),lab_energy_span=endpoints(1/direct),
                lab_positive_root_span=endpoints(1/fraction(roots)),lab_signed_roots=signed,
                open_gateway=open_checks)
