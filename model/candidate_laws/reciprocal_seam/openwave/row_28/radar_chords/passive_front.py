"""Clock a matched native free-field echo before release of its journal copy."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import pairwise, product
import json
from math import asin, atan2, ceil, floor, inf, log, nextafter, pi, sqrt
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_03.local_clock_fringe.attachments import GAIN, GAPS, hand_chip
from .experiment import RELEASE, digest, intersection, require, sinh
from .locality import sha, sides


ARCHIVE = Path('/Volumes/My Passport/OPH Universes/Reciprocal Seam') / RELEASE / 'observations'
RUN = 'level202-r3000'
RUN_SHA = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47'
SOURCE = 13
ARMS = ((13, 9, 12, 7, 6, 0, 24), (13, 11, 10, 14, 20, 18, 19))
PAIR = tuple((ARMS[0][i], ARMS[1][i]) for i in (2, 4, 6))
READ = (1597173437, 1597173439)
LAST, SHOTS, ALPHA = 24, 1 << 29, 0.01
EXPOSURE = pi/6
WINDOW = (0.0, 14.0)  # predeclared acquisition range in exchange-exposure units


def edge(a, b):
    return min(a, b), max(a, b)


def load(archive):
    folder = archive/RUN
    manifest = folder/'manifest.json'
    require(sha(manifest) == RUN_SHA, 'Different run manifest')
    run = json.loads(manifest.read_text())
    rel = 'face-field/manifest.json'
    chart = folder/rel
    actual = sha(chart)
    require(run['release'] == RELEASE and run['run'] == RUN and actual == run['files'][f'{RUN}/{rel}']['sha256'],
            'Different electric chart')
    raw = json.loads(chart.read_text())
    faces = tuple(tuple(map(int, f)) for f in raw['declared_faces_by_offset'])
    edges = tuple((int(a), int(b)) for a, b, _ in raw['chart_edges_and_initial_outward_thirds'])
    require(raw['field_step'] == '1/3' and raw['initial_face_field'] == 0 and len(faces) == 27,
            'Unexpected declared field law or chart')
    rim = [{edge(a, b): (1 if a < b else -1) for a, b in sides(f)} for f in faces]
    require([j for j, r in enumerate(rim) if READ in r] == [SOURCE], 'Return seam is not source-private')
    link = {j: set() for j in range(len(faces))}
    for i, a in enumerate(rim):
        for j, b in enumerate(rim[:i]):
            overlap = a.keys() & b.keys()
            if overlap:
                require(len(overlap) == 1 and all(a[e] == -b[e] for e in overlap), 'Inconsistent face orientation')
                link[i].add(j)
                link[j].add(i)
    for arm in ARMS:
        require(all(b in link[a] for a, b in pairwise(arm)), 'Prepared arm discontinuity')
    return faces, edges, link, actual


def paths(graph, start):
    routes = {start: (start,)}
    q = deque([start])
    while q:
        a = q.popleft()
        for b in sorted(graph[a] - routes.keys()):
            routes[b] = (*routes[a], b)
            q.append(b)
    return routes


def prepared_stocks(faces, edges, source=SOURCE):
    graph = {o: set() for e in edges for o in e}
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    home = faces[source][0]
    routes = paths(graph, home)
    refs = sorted(set(routes)-set(faces[source]))[:3]
    require(len(refs) == 3, 'Not enough exterior charge references')
    flux, stock = Counter(), dict.fromkeys(graph, 4)
    stock[home] = 5
    for ref in refs:
        stock[ref] = 1
        for a, b in pairwise(reversed(routes[ref])):
            flux[edge(a, b)] += 1 if a < b else -1
    return flux, stock, refs


class MaterialHand:
    def __init__(self):
        hamiltonian, prep = hand_chip()
        self.shots = np.random.default_rng(2026120428)
        self.advance = expm(-1j * EXPOSURE * hamiltonian)
        self.state = expm(-1j * .29 * hamiltonian) @ np.concatenate(prep, axis=1)
        self.records = []

    def latch(self):
        counts = self.shots.binomial(SHOTS, np.abs(self.state[0])**2)
        self.records.append(counts.reshape(2, 2).tolist())

    def step(self):
        self.state = self.advance @ self.state

    @property
    def phase_half_width(self):
        count = 4 * len(self.records)
        epsilon = sqrt(log(2*count/ALPHA)/(2*SHOTS))
        return 2*asin(sqrt(2)*epsilon/GAIN) + 1e-10


def capture(faces, edges, flux, stock, omitted, sign, hand=None, *, source=SOURCE, read=READ):
    active = tuple(f for i, f in enumerate(faces) if i not in omitted)
    field, loads = ElectricField(edges, flux, faces=active), stock.copy()
    route = faces[source]
    if sign < 0:
        route = (route[0], *reversed(route[1:]))
    for a, b in sides(route) if sign else ():
        term = swap_term(loads[a], loads[b], field.read(a, b))
        loads[a], loads[b] = term.left, term.right
        field.apply_term(a, b, term)
    div = {o: CHARGE_THIRDS[s] for o, s in stock.items()}
    require(loads == stock and field.divergence() == div, 'Pulse did not restore the launch stock')
    received = []
    for _ in range(LAST + 1):
        word = field.read(*read)
        require(word == -field.read(*read[::-1]), 'Both ends must record opposite signs')
        received.append(word)
        if hand is not None:
            hand.latch()
        field.step(Q(1, 3))
        if hand is not None:
            hand.step()
    require(field.divergence() == div, 'A free step changed a charge record')
    return received


def first(word, threshold=Q(0)):
    return next((i for i, value in enumerate(word) if abs(value) > threshold), None)


def crossed(faces, edges, source, target):
    rims = [{edge(*s) for s in sides(f)} for f in faces]
    read = min(rims[target] - set.union(*(r for i,r in enumerate(rims) if i != target)))
    flux, stock, _ = prepared_stocks(faces, edges, source)
    plus, park = [capture(faces, edges, flux, stock, (), k, source=source, read=read) for k in (1,0)]
    difference = [p-b for p,b in zip(plus,park,strict=True)]
    n = first(difference)
    return {'from_face':source, 'receiving_signed_seam':read, 'leading_cross_step':n, 'leading_flux':str(difference[n])}


def decode(launch, captured, delta):
    # The winding set uses a fixed acquisition window, not the kick index.
    lo, hi = WINDOW
    options = []
    for x, y, gap in zip(launch, captured, GAPS, strict=True):
        phase = lambda p: atan2(p[1]/SHOTS-1/6, p[0]/SHOTS-1/6)
        diff = phase(y)-phase(x)
        ks = range(ceil((gap*lo-diff-delta)/(2*pi)), floor((gap*hi-diff+delta)/(2*pi))+1)
        options.append([(max(lo, (diff+2*pi*k-delta)/gap), min(hi, (diff+2*pi*k+delta)/gap)) for k in ks])
    joint = [(max(a, c), min(b, d)) for (a,b), (c,d) in product(*options) if max(a,c) <= min(b,d)]
    require(len(joint) == 1, 'No unique resolved clock winding')
    return joint[0]


def scaled_clock_test(timed):
    # Model under test: two fixed bearings with equal proper ranges d,2d,3d.
    # Use only fitted hand intervals, treating d as unknown. No Planck time.
    d = None
    chords = []
    for k, row in enumerate(timed, 1):
        a, b, t = (iv.mpf(row[key]['capture_elapsed']) for key in ('A', 'B', 'AB'))
        chords.append(t-(a+b)/2)
        for q in (a,b):
            d = q/(2*k) if d is None else intersection(d, q/(2*k))
            require(d is not None, 'Equal-range scale hypothesis already fails')
    u, v, w = (s/(2*d) for s in chords)
    require(0 < u.a and u.b < 1 and v.a > 2*u.b and v.b < u.a+1,
            'No resolved apparent finite positive curvature from first two chords')

    def bracket(a, b):
        # F decreases strictly in x on the stated domain. Use signed interval inequalities.
        lo, hi = Q(1, 32), Q(16)

        def value(x):
            x = iv.mpf(x.numerator)/x.denominator
            return sinh(b*x) - (iv.exp(x)+iv.exp(-x))*sinh(a*x)

        require(value(lo).a > 0 and value(hi).b < 0, 'Curvature root is not bracketed')
        for _ in range(42):
            mid = (lo+hi)/2
            sign = value(mid)
            if sign.a > 0:
                lo = mid
            elif sign.b < 0:
                hi = mid
            else:
                break
        return lo, hi

    lower = bracket(u.b, v.a)[0]
    upper = bracket(u.a, v.b)[1]
    x = iv.mpf([float(lower), float(upper)])  # endpoints are exactly representable dyadics
    # The doubly fitted predicted value is sinh((v+1)x)+sinh((v-1)x)-sinh(ux).
    # Use mean-value bounds relative to the measured sinh(w*x), retaining
    # the dependency on one common x rather than subtracting independent hulls.
    left_lip = (iv.exp(max((v.b+1)*x.b,w.b*x.b))+iv.exp(-max((v.b+1)*x.b,w.b*x.b)))/2
    right_lip = (iv.exp(abs(v-1).b*x.b)+iv.exp(-abs(v-1).b*x.b))/2
    margin = sinh(u.a*x.a) - left_lip*x.b*max(iv.mpf(0),v.b+1-w.a) - right_lip*x.b*max(iv.mpf(0),v.b-1)
    require(margin.a > 0, 'Held curvature alternative is not excluded at clock precision')
    return {'apparent_h_times_d': [float(lower),float(upper)],
            'held_sinh_discrepancy_lower_bound': nextafter(float(margin.a), -inf),
            'held_clock_rejects_apparent_curvature': True,
            'flat_excluded_by_second_chord': True}


def audit(archive):
    faces, edges, link, chart_sha = load(archive)
    flux, stock, refs = prepared_stocks(faces, edges)
    choices = {(), *((j,) for pair in PAIR for j in pair), *PAIR}
    waves, receipts = {}, {}
    # No data about the return window are used when latching the material hand.
    # The common arm has a paired source word and bank at EVERY appointment.
    hand = MaterialHand()
    for omitted in sorted(choices):
        arm = {sign: capture(faces, edges, flux, stock, omitted, sign,
                             hand if (omitted, sign) == ((), 1) else None) for sign in (-1,0,1)}
        words = [p-z for p,z in zip(arm[1],arm[0],strict=True)]
        require(all(p+q == 2*z for p,q,z in zip(arm[1],arm[-1],arm[0],strict=True)), 'Pulse sign control failed')
        waves[omitted] = words
        receipts[str(omitted)] = digest({sign: [str(v) for v in x] for sign,x in arm.items()})
    rows, effects = [], []
    source_paths = paths(link, SOURCE)
    for a,b in PAIR:
        all_, na, nb, none = (waves[k] for k in ((),(a,),(b,),(a,b)))
        diff = {'A': [u-v for u,v in zip(all_,na,strict=True)],
                'B': [u-v for u,v in zip(all_,nb,strict=True)],
                'AB': [u-v-w+z for u,v,w,z in zip(all_,na,nb,none,strict=True)]}
        idx = {name: first(word) for name,word in diff.items()}
        da, db = len(source_paths[a])-1, len(source_paths[b])-1
        cross = len(paths(link,a)[b])-1
        require(idx == {'A': 2*da, 'B': 2*db, 'AB': da+db+cross}, 'First-return path theorem failed')
        directed = [crossed(faces, edges, p, q) for p,q in ((a,b),(b,a))]
        require(all(c['leading_cross_step'] == cross for c in directed), 'Independent directed wave check failed')
        rows.append(idx)
        effects.append({'faces': [a,b], 'face_offsets': [faces[a],faces[b]], 'leading_flux': {k:str(w[idx[k]]) for k,w in diff.items()},
                        'earliest_ab_with_flux_floor': {str(floor): first(diff['AB'],floor) for floor in (Q(1,10**7),Q(1,10**5))},
                        'native_face_graph_cross_steps': cross, 'independent_directed_cross_controls': directed})
    error = hand.phase_half_width
    launch = hand.records[0]
    timed = []
    for group in rows:
        record = {}
        for label,stamp in group.items():
            postpone = stamp + (2 if label == 'AB' else 0)
            arrival, late_copy_poll = hand.records[stamp], hand.records[postpone]
            elapsed = decode(launch, arrival, error)
            # The software queue transports the captured bank unchanged. As a
            # negative control, time the same receipt by polling the hand late.
            copied = json.loads(json.dumps(arrival))
            default = decode(launch, copied, error)
            polled = decode(launch, late_copy_poll, error)
            require(elapsed == default and elapsed[0] <= stamp*EXPOSURE <= elapsed[1], 'Captured clock misses its registered event')
            require(postpone == stamp or polled[0] > elapsed[1], 'Software hold was not discriminated')
            record[label] = {'capture_elapsed': elapsed, 'if_using_hand_at_delayed_readout': polled,
                             'first_signal_step': stamp, 'delayed_publish_step': postpone,
                             'launch_counts': launch, 'latched_counts': arrival, 'hand_counts_at_delayed_readout': late_copy_poll}
        timed.append(record)
    return {'release': RELEASE, 'run_manifest_sha256': RUN_SHA, 'field_chart_sha256': chart_sha,
            'sender_seam': READ, 'source_face': SOURCE, 'reference_owners': refs, 'prepared_arms': ARMS,
            'effects': effects, 'clock_records': timed, 'complete_source_phase_banks': hand.records,
            'clock_model': {'shots_per_bank': SHOTS, 'simultaneous_level': 1-ALPHA,
                        'one_pi_over_six_clock_exposure_per_kick_commissioned': True, 'elapsed_phase_half_width': error},
            'retained_signed_streams_sha256': receipts, 'scale_free_timing_test': scaled_clock_test(timed),
            'scope': 'Matched commissioned free electric curls and phase readout. Neither physical optics nor proper time certified.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=ARCHIVE)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    raw = json.dumps(audit(args.archive), indent=2, sort_keys=True)+'\n'
    if args.verify:
        require(raw == Path(__file__).with_name('passive-front.json').read_text(), 'Reacquired receipt differs')
        print('Verified passive front, material clock, delay and held comparison')
    else:
        print(raw,end='')
