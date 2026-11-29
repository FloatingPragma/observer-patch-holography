"""Independent full-network route clocks, including every renewal erasure.

Subset dynamic programming enrolls the best blank walk for every subset of
paid contacts. It compresses every paid traversal order and orientation, not
a preselected circuit. Native source and local decoder banks remain separate.
"""

from collections import deque
from fractions import Fraction as Q
from math import log, sqrt

import numpy as np

from .. import material, measure as population

N = 2**36
CAP_MULTIPLIER = 32
RISK = .005
LOCAL_RISK = .005
SEED = 681703


def release(lengths):
    degree = len(lengths)-1
    return (sum(x*x for x in lengths[1:])-degree)/(lengths[0]*lengths[0])-degree


def release_band(bands):
    degree = len(bands)-1
    low = sum(x[0]*x[0] for x in bands[1:])-degree
    high = sum(x[1]*x[1] for x in bands[1:])-degree
    candidates = [v/(r*r)-degree for v in (low, high) for r in bands[0]]
    return min(candidates), max(candidates)


def local_forecasts(old, name, dose, reference, statistics):
    arm = old['arms'][name]
    n = old['local_shots']
    assert n == population.N and old['local_comparisons'] == population.FAMILY
    error = sqrt(log(2*population.FAMILY/LOCAL_RISK)/(2*n))*(1+1e-12)+1e-12
    alpha = (dose-population.LOW)/(population.HIGH-population.LOW)
    samples = arm['inputs']['pass_counts']
    result = {'two_dose': []}
    for left, right in zip(*samples, strict=True):
        value = ((1-alpha)*left+alpha*right)/n
        radius = (abs(1-alpha)+abs(alpha))*error+1e-12
        result['two_dose'].append([Q(value-radius), Q(value+radius)])
    if dose == 0:
        t, u = reference
        scores = np.array([-log(float(x)) for x in t])
        scores -= (max(scores)+min(scores))/2
        gain = sum(float(y-x)*k for x, y, k in zip(t, u, scores, strict=True))
        a, b = statistics['original'][:2]
        A, B = statistics['source'][:2]
        base, change = float(a+b/4), float(A+B/4-a-b/4)
        bands = []
        for heads, coincidence in zip(arm['inputs']['four_head_counts'], arm['inputs']['target_partial'], strict=True):
            charge = sum((count/n-float(x))*score for count, x, score in zip(heads, t, scores, strict=True))
            center = base+change*charge/gain+coincidence/(4*n)
            radius = abs(change)*error*sum(abs(x) for x in scores)/gain+error/4+1e-12
            bands.append([Q(center-radius), Q(center+radius)])
        result['joint_head_and_coincidence'] = bands
    assert all(0 < lo <= hi < Q(1, 2) for bands in result.values() for lo, hi in bands)
    return result


class Routes:
    def __init__(self, whole, blank):
        self.whole = whole
        self.blank = blank
        self.ends = np.array(whole.contacts, dtype=int).ravel()
        self.dp = {}
        self.bfs = {}

    def tree(self, start):
        if start in self.dp:
            return self.dp[start]
        unreachable = 10000
        costs = np.full((256, 16), unreachable, dtype=np.int16)
        parent = np.full((256, 16), -1, dtype=np.int16)
        for j, (a, b) in enumerate(self.whole.contacts):
            costs[1 << j, 2*j+1] = self.blank[start, a]
            costs[1 << j, 2*j] = self.blank[start, b]
        for mask in range(1, 256):
            for j in range(8):
                if mask >> j & 1:
                    continue
                for source_side in (0, 1):
                    target = self.whole.contacts[j][source_side]
                    candidates = costs[mask].astype(int)+self.blank[self.ends, target]
                    at = int(candidates.argmin())
                    end = 2*j+1-source_side
                    value = int(candidates[at])
                    if value < costs[mask | (1 << j), end]:
                        costs[mask | (1 << j), end] = value
                        parent[mask | (1 << j), end] = at
        self.dp[start] = costs, parent
        return costs, parent

    def blank_path(self, start, end):
        if start not in self.bfs:
            parent = np.full(self.whole.blank.shape[0], -1, dtype=int)
            parent[start] = start
            queue = deque([start])
            while queue:
                u = queue.popleft()
                for v in self.whole.blank[u].indices:
                    if parent[v] < 0:
                        parent[v] = u
                        queue.append(int(v))
            assert np.all(parent >= 0)
            self.bfs[start] = parent
        parent = self.bfs[start]
        path = [end]
        while path[-1] != start:
            path.append(int(parent[path[-1]]))
        path.reverse()
        assert len(path)-1 == self.blank[start, end]
        return path

    def options(self, start, end):
        costs, parent = self.tree(start)
        result = [dict(mask=[], blank=int(self.blank[start, end]), paid_order=[],
                       walk=self.blank_path(start, end))]
        for mask in range(1, 256):
            candidates = costs[mask].astype(int)+self.blank[self.ends, end]
            last = int(candidates.argmin())
            best = int(candidates[last])
            if best+2*mask.bit_count() > self.blank[start, end]:
                continue
            remaining = mask
            paid = []
            at = last
            while remaining:
                j, arrival = divmod(at, 2)
                paid.append((j, 1-arrival))
                previous = int(parent[remaining, at])
                remaining ^= 1 << j
                at = previous
            assert at == -1
            paid.reverse()
            assert {j for j, _ in paid} == {j for j in range(8) if mask >> j & 1}
            walk = [start]
            blank_count = 0
            for j, source_side in paid:
                a, b = self.whole.contacts[j][source_side], self.whole.contacts[j][1-source_side]
                segment = self.blank_path(walk[-1], a)
                walk.extend(segment[1:])
                blank_count += len(segment)-1
                walk.append(b)
            segment = self.blank_path(walk[-1], end)
            blank_count += len(segment)-1
            walk.extend(segment[1:])
            assert blank_count == best
            result.append(dict(mask=sorted(j for j, _ in paid), blank=best,
                               paid_order=[list(v) for v in paid], walk=walk))
        return result


def star(whole, pair, routes):
    u, v = pair
    links = [(u, v)] + [(v, int(k)) for k in whole.neighbors[u] if k >= 0]
    links += [(u, int(k)) for k in whole.neighbors[v] if k >= 0]
    return [dict(start=a, end=b, routes=routes.options(a, b)) for a, b in links]


def rate_values(model):
    return [1/model[0]]*8


def path_ranges(links, rates):
    return [min(Q(option['blank'])+sum(1/rates[j] for j in option['mask'])
                for option in link['routes']) for link in links]


def forecast(links, rate_bands):
    ranges = []
    for link in links:
        low = min(Q(option['blank'])+sum(1/rate_bands[j][1] for j in option['mask']) for option in link['routes'])
        high = min(Q(option['blank'])+sum(1/rate_bands[j][0] for j in option['mask']) for option in link['routes'])
        ranges.append((low, high))
    return release_band(ranges)


def outward(band):
    return [float(np.nextafter(float(band[0]), -np.inf)), float(np.nextafter(float(band[1]), np.inf))]


def acquire(links, rates, rng, total_legs):
    cap = CAP_MULTIPLIER*N
    result, bands, overflow = [], [], False
    for link in links:
        alternatives = []
        records = []
        for option in link['routes']:
            lo = hi = float(option['blank'])
            legs = []
            for j in option['mask']:
                failures = int(rng.negative_binomial(N, float(rates[j])))
                trials = N+failures
                exceeded = trials > cap
                overflow |= exceeded
                # Union bound over all possible stopping lengths up to the
                # declared applicability cap: no fixed-length assumption at
                # a negative-binomial stopping time.
                radius = sqrt(log(2*total_legs*cap/RISK)/(2*trials))*(1+1e-12)+1e-13
                p = N/trials
                assert p-radius > 0
                if not exceeded:
                    assert p-radius <= float(rates[j]) <= p+radius
                lo += 1/(p+radius)
                hi += 1/(p-radius)
                legs.append(dict(contact=j, successes=N, failures=failures, clock_ticks=trials,
                                 applicability_cap_exceeded=exceeded, rate_radius=radius))
            alternatives.append((lo, hi))
            records.append(dict(mask=option['mask'], blank_hops=option['blank'],
                                blank_clock_ticks=N*option['blank'], paid_legs=legs,
                                total_end_to_end_ticks=N*option['blank']+sum(v['clock_ticks'] for v in legs)))
        bands.append((min(x[0] for x in alternatives), min(x[1] for x in alternatives)))
        result.append(dict(start=link['start'], end=link['end'], routes=records))
    # A1e-9 final slack exceeds binary64 propagation at this finite graph's
    # diameter53 and chord at least1. Exact rational truth is checked below.
    band = release_band(bands)
    observed = [float(band[0])-1e-9, float(band[1])+1e-9]
    exact = release(path_ranges(links, rates))
    if not overflow:
        assert observed[0] <= float(exact) <= observed[1]
    return dict(completed_per_candidate_route=N, optional_stopping_cap=cap,
                overflow=overflow, release_interval=None if overflow else observed,
                routes=result, exact_release=str(exact))


def build(archive, whole, blank, reports, models, old):
    selected = []
    for dose, left, right in ((0, 'repaired', 'unloaded'), (480, 'repaired', 'ordinary_match')):
        report = next(r for r in reports if (r['dose'], r['left'], r['right']) == (dose, left, right))
        for sign in ('inward', 'outward'):
            selected.append(dict(dose=dose, left=left, right=right, sign=sign, **report['examples'][sign]))
    selected.append(dict(dose=0, left='repaired', right='unloaded', sign='old_pair_control',
                         pair=[archive['start'], archive['probe']]))
    routes = Routes(whole, blank)
    for item in selected:
        item['star'] = star(whole, item['pair'], routes)
        for name in (item['left'], item['right']):
            cost, k, m, _ = models[item['dose'], name]
            direct = [Q(int(k[link['start'], link['end']]))+int(m[link['start'], link['end']])*cost
                      for link in item['star']]
            assert direct == path_ranges(item['star'], rate_values(models[item['dose'], name]))
    legs = 2*sum(len(option['mask']) for item in selected for link in item['star'] for option in link['routes'])
    assert legs > 0
    reference = material.head_reference()
    statistics = material.source.records()[2]
    rng = np.random.default_rng(SEED)
    out = []
    for item in selected:
        receivers = {}
        local = {}
        for name in (item['left'], item['right']):
            rates = rate_values(models[item['dose'], name])
            predictions = local_forecasts(old, name, item['dose'], reference, statistics)
            local[name] = {tag: outward(forecast(item['star'], bands)) for tag, bands in predictions.items()}
            receivers[name] = acquire(item['star'], rates, rng, legs)
            for lo, hi in local[name].values():
                assert lo <= float(Q(receivers[name]['exact_release'])) <= hi
        left, right = receivers[item['left']], receivers[item['right']]
        exact_delta = Q(left['exact_release'])-Q(right['exact_release'])
        band = ([left['release_interval'][0]-right['release_interval'][1],
                 left['release_interval'][1]-right['release_interval'][0]]
                if not left['overflow'] and not right['overflow'] else None)
        forecast_delta = {tag: [local[item['left']][tag][0]-local[item['right']][tag][1],
                               local[item['left']][tag][1]-local[item['right']][tag][0]]
                          for tag in local[item['left']]}
        if band is not None:
            assert band[0] <= float(exact_delta) <= band[1]
        # Route-disabled control is exact: every paid contact is excluded,
        # all native blank routes remain and every packet arrives in its
        # known integer number of blank-clock units.
        blank_lengths = [Q(int(blank[link['start'], link['end']])) for link in item['star']]
        disabled_release = release(blank_lengths)
        out.append(dict(dose=item['dose'], left=item['left'], right=item['right'], sign_class=item['sign'],
                        pair=item['pair'], common_initial_chord=item.get('common_initial_chord'),
                        complete_candidate_stars=item['star'], local_forecasts=local,
                        local_change_predictions=forecast_delta, receivers=receivers,
                        exact_change=str(exact_delta), measured_change_interval=band,
                        measured_nonzero=bool(band is not None and (band[0] > 0 or band[1] < 0)),
                        paid_disabled_control=dict(exact_release=str(disabled_release),
                            source_change_when_paid_disabled=0, ordinary_change_when_paid_disabled=0,
                            active_left_minus_paid_disabled=str(Q(left['exact_release'])-disabled_release),
                            active_right_minus_paid_disabled=str(Q(right['exact_release'])-disabled_release),
                            blank_lengths=list(map(str, blank_lengths)),
                            end_to_end_ticks_for_N_messages=[int(x)*N for x in blank_lengths])))
    old_control = out[-1]
    assert Q(old_control['receivers']['repaired']['exact_release']) == Q(8, 13)
    assert Q(old_control['receivers']['unloaded']['exact_release']) == Q(8, 13)
    assert Q(old_control['exact_change']) == 0
    return dict(scope='Fresh end-to-end renewal clocks on the unrestricted graph; candidate routes include every potentially winning paid subset/order/orientation.',
                completed_messages_per_candidate=N, total_paid_legs=legs, seed=SEED,
                simultaneous_clock_family_confidence=1-RISK,
                raw_local_bank_reanalysis_confidence=1-LOCAL_RISK,
                raw_local_count_family=population.FAMILY,
                joint_local_and_clock_confidence_at_least=1-RISK-LOCAL_RISK,
                overflow_policy='All successes/erasures are retained. If a stopping time exceeds32N the full timing record remains, but its finite-family interval is unresolved.',
                witnesses=out)
