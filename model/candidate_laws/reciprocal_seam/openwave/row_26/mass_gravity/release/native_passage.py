"""Date the first accepted neutral-stock transfer with two adjacent observers and a local field hand."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .....electric import ElectricField, repair_terms, swap_term
from ...instrumented_survey.autonomous import phase_table, winding
from ...rim_capacity.acquire import GUARD, KAPPA, enrolled_graph, load, mounted_rows, require
from ...source_force.measure import ring_generator

HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[1] / 'source_force/readings.json'
OUT = HERE / 'native-passage.json'
EXPOSURE = Q(1, 2)  # Commissioned material exposure per field update.
READ_UNTIL = 6


def edge(a, b):
    return tuple(sorted((a, b)))


def aperture(source):
    faces = source['optical']['faces']
    ring = source['exterior_ring']
    a, b = source['optical']['stations']
    require(ring == faces[0] and [a, b] == [ring[2], ring[0]], 'Different stations')
    installs = [(a, 1597170322, edge(a, ring[3])), (b, ring[1], edge(b, GUARD))]
    edges = sorted({edge(u, v) for f in faces for u, v in zip(f, f[1:] + f[:1], strict=True)}
                   | {edge(s, reserve) for s, reserve, _ in installs})
    return dict(faces=faces, ring=ring, installations=installs, edges=edges)


def survey(config, archive, manifests):
    samples = []
    for name, digest in manifests.items():
        run = archive / name
        require(sha256((run / 'manifest.json').read_bytes()).hexdigest() == digest, 'Wrong release')
        row = mounted_rows(archive, int(name.split('-r')[1]))
        peers = enrolled_graph(row)
        keys = np.memmap(run/'material/keys.u64', dtype='<u8', mode='r')
        flux = np.memmap(run/'material/electric.i8', dtype='i1', mode='r', shape=(len(keys), 8))

        def signed(a, b):
            i = int(np.searchsorted(keys, a))
            require(keys[i] == a and b in peers(a).values(), 'Missing enrollment')
            return int(flux[i, row(a)[0].index(b)])

        for f in config['faces']:
            turns = {(row(b)[0].index(c) - row(b)[0].index(a)) % 3
                     for a, b, c in zip(f, f[1:]+f[:1], f[2:]+f[:2], strict=True)}
            require(len(turns) == 1 and 0 not in turns, 'Different physical face')
        values = []
        for a, b in config['edges']:
            value = signed(a, b)
            require(value != -128 and value == -signed(b, a), 'Disputed field pointer')
            values.append(value)
        samples.append(values)
    require(samples[0] == samples[1], 'Level 202 cuts disagree')
    return samples[0]


def receiver_mark(field, config, sense, tag, guard):
    # B's usual spare port is part of the live guide. Borrow the charged
    # reserve from parked observer C only while writing the clock or reply.
    # The conjugated swaps restore the intermediate stocks on both trips.
    face = config['faces'][1]
    b, spare, _ = config['installations'][1]
    store = 1597173354
    route = [store, GUARD, b, spare]
    stocks = dict.fromkeys(set(face) | set(route), 4-tag)
    stocks.update({store:5, GUARD:guard, b:tag})
    original = stocks.copy()
    def exchange(a,b):
        term = swap_term(stocks[a], stocks[b], field.read(a,b))
        field.apply_term(a,b,term)
        stocks[a], stocks[b] = term.left, term.right

    path = list(zip(route, route[1:]))
    delivery = path + [(v,u) for u,v in reversed(path[:-1])]
    for u,v in delivery:
        exchange(u,v)
    i = face.index(b)
    cycle = face[i:]+face[:i]
    if sense < 0:
        cycle = [b]+cycle[:0:-1]
    tour = list(zip(cycle,cycle[1:]+cycle[:1],strict=True))
    for u,v in tour:
        exchange(u,v)
    exchange(b,spare)
    for u,v in reversed(tour):
        exchange(v,u)
    exchange(b,spare)
    for u,v in reversed(delivery):
        exchange(v,u)
    require(stocks == original, 'Reply or delivery retained a stock')


def clock_and_reply(config, pointers):
    base = dict(zip(config['edges'], pointers, strict=True))
    taps = [i[2] for i in config['installations']]
    table = phase_table(5)

    def run(reply_at, tag=0, guard=4):
        fields = [ElectricField(config['edges'], base, faces=config['faces']) for _ in range(3)]
        blank, hand, marked = fields
        # Clock prepared before installing the neutral tag. The return mark
        # is commissioned on the successful branch only, after the stock read.
        for f in (hand, marked):
            winding(f, config, 0, 1)
            receiver_mark(f, config, 1, tag, guard)
        gains = [hand.read(*tap)-blank.read(*tap) for tap in taps]
        require(all(abs(v) == 3 for v in gains), 'Clock phase invisible')
        prev = [Q(1), Q(1)]
        phases, returns = [], []
        for _ in range(READ_UNTIL+3):
            now = [(hand.read(*tap)-blank.read(*tap))/g for tap, g in zip(taps, gains, strict=True)]
            pairs = list(zip(prev, now, strict=True))
            a, b = [table[p] for p in pairs]
            phases.append(dict(A=[str(v) for v in pairs[0]], B=[str(v) for v in pairs[1]]))
            if b == reply_at:
                receiver_mark(marked, config, -1, tag, guard)
            # A's hand and the reply are separated on matched replicas.
            signal = marked.read(*taps[0]) - hand.read(*taps[0])
            if signal:
                returns.append((a, str(signal)))
            prev = now
            for f in fields:
                f.step()
        return phases, returns

    phases, blank = run(None)
    require(not blank, 'Unmarked field reports a return')
    responses = []
    for t in range(1, READ_UNTIL+2):
        actual, marks = run(t)
        require(actual == phases and marks[0][0] == t+1 and abs(Q(marks[0][1])) == Q(1,3),
                'First local field return or phase changed')
        responses.append(dict(B_emission=t, A_first_mark=marks[0][0], A_amplitude=marks[0][1]))
    for tag, guard in product((0,4), repeat=2):
        require(run(1,tag,guard) == run(1), 'Return changed with local stock identity')
    return phases, responses


def matter(tag, medium, guard, launched):
    tag_count = int(launched) + int(guard == tag)
    if not tag_count:
        return np.zeros((1,1)), [(medium,)*7], 0
    h, _, states = ring_generator(tag, medium, tag if tag_count == 2 else medium, True)
    index = {s:i for i, s in enumerate(states)}
    opening = [medium]*6 + [guard]
    if launched:
        opening[2] = tag
    # Independently rebuild every Hamiltonian column from registered link
    # terms. Neutral exchanges leave every incoming field pointer intact.
    links = [(j,(j+1)%6) for j in range(6)] + [(0,6)]
    for i, state in enumerate(states):
        column = Counter()
        for a, b in links:
            s, t = state[a], state[b]
            term = swap_term(s,t,3)
            require(term.flux == 3 and repair_terms(s,t,3)[0].collar is None, 'Tag writes charge or collar')
            swapped = list(state)
            swapped[a], swapped[b] = term.left, term.right
            column[i] += KAPPA*(load(s)-load(t))**2 + Q(1,2)
            column[index[tuple(swapped)]] -= Q(1,2)
        require(all(h[j,i] == column[j] for j in range(len(h))), 'Native generator mismatch')
    return h, states, index[tuple(opening)]


def local_flow(h, states, opening, tag, guard):
    """Fresh free replicas. Analyse the incoming ring[1]--B bond at one B phase."""
    # Conditioning on the guard retaining its opening leaves one tag on the
    # whole ring. The two tested basis vectors are consequently unique.
    b, near = [next(i for i,s in enumerate(states) if s[j] == tag and s[-1] == guard)
               for j in (0,1)]
    require(h[b,near] == -.5, 'Different guide current calibration')
    # The unlike-stock swap has the same diagonal cost in either order.
    # Positive exposures pi/2 and 3pi/2 implement opposite quadratures.
    dimer = np.array([[float(KAPPA)+.5,-.5],[-.5,float(KAPPA)+.5]])
    gates = [expm(-1j*angle*dimer) for angle in (np.pi/2,3*np.pi/2)]
    def quadratures(pair):
        readings = [float(abs((gate@pair)[0])**2) for gate in gates]
        current = (readings[0]-readings[1])/2
        require(abs(current + np.imag(np.conj(pair[0])*pair[1])) < 2e-14,
                'Local analyzer differs from native continuity current')
        return [round(v,12) for v in (*readings,current)]
    controls = [quadratures(np.array([1,1j*sign])/np.sqrt(2)) for sign in (-1,1)]
    require(controls == [[1.,0.,.5],[0.,1.,-.5]], 'Opposite-flow controls unresolved')
    readings = []
    for tick in (1,2,4,6):
        vec = expm(-1j*h*float(tick*EXPOSURE))[:,opening]
        pair = vec[[b,near]]
        plus, minus, current = quadratures(pair)
        readings.append(dict(B_phase=tick, pass_with_guard=round(float(abs(vec[b])**2),12),
                             B_after_quarter=plus, B_after_three_quarters=minus,
                             inward_bond_current_per_material_exposure=current))
    return dict(same_B_probability_opposite_current_controls=controls, fresh_free_flight=readings)


def transfers(tag, medium, guard, launched):
    h, states, i = matter(tag, medium, guard, launched)
    labels = [(s[0] == tag, s[-1] == guard) for s in states]
    groups = {k:np.array([j for j,g in enumerate(labels) if g == k], dtype=int) for k in set(labels)}
    accepted = groups.get((True,True), [])
    require(len(accepted) == int(launched), 'Coincidence does not identify net transfer')
    if launched:
        require(h[accepted[0],i] == 0 and (h@h)[accepted[0],i] == .25,
                'Two-hop opening coefficient changed')
    direct = sum(h[j,i]**2 for j,s in enumerate(states) if s[0] == tag)
    require(direct == (.25 if guard == tag else 0), 'One-hop false-arrival control changed')

    trials = []
    for cadence, guard_required in ((1,True),(2,True),(1,False)):
        u = expm(-1j * h * float(cadence * EXPOSURE))
        require(np.max(abs(u.conj().T@u-np.eye(len(h)))) < 2e-14, 'Nonunitary flight')
        rho = np.zeros_like(u)
        rho[i,i] = 1
        hits = []
        for tick in range(cadence, READ_UNTIL+1, cadence):
            free = u @ rho @ u.conj().T
            rho = np.zeros_like(u)
            hit = 0.
            for (at_mouth, retained), ids in groups.items():
                block = np.ix_(ids, ids)
                if at_mouth and (retained or not guard_required):
                    hit += float(np.trace(free[block]).real)
                else:
                    # Both observers make sharp reads. Distinct unsuccessful
                    # outcomes are kept as an incoherent mixture.
                    rho[block] = free[block]
            hits.append((tick, hit))
            require(abs(sum(p for _,p in hits)+np.trace(rho).real-1) < 3e-14, 'Lost failed outcomes')
        trials.append(dict(inspect_every=cadence, guard_required=guard_required,
                           first_accepted=[[t,round(p,12)] for t,p in hits],
                           no_hit_through_last=round(float(np.trace(rho).real),12)))
    flow = local_flow(h,states,i,tag,guard) if launched else None
    return dict(tag=tag, medium=medium, initial_guard=guard, launched=launched, local_flow=flow,
                tag_count=int(launched)+int(guard == tag), guarded_two_hop_H_squared='1/4' if launched else None,
                bare_one_hop_probability_coefficient=str(Q(float(direct))), trials=trials)


def experiment(archive):
    source = json.loads(INPUT.read_bytes())
    config = aperture(source)
    pointers = survey(config, archive, source['manifests']) if archive else json.loads(OUT.read_bytes())['archived_field']
    phases, responses = clock_and_reply(config, pointers)
    trials = [transfers(tag, 4-tag, guard, launched)
              for tag, guard, launched in product((0,4),(4,0),(False,True))]
    for arm in trials:
        other = next(t for t in trials if t['tag'] == 4-arm['tag'] and t['initial_guard'] == 4-arm['initial_guard']
                     and t['launched'] == arm['launched'])
        require(arm['trials'] == other['trials'], 'Complemented readers disagree')
        fast, slow, bare = [1-t['no_hit_through_last'] for t in arm['trials']]
        if arm['launched']:
            require(min(fast,slow) > 0 and abs(fast-slow) > .001, 'Inspection cadence not resolved')
        else:
            require(fast == slow == 0 and (bare > 0) == (arm['initial_guard'] == arm['tag']),
                    'Blank did not distinguish the two readers')
    return dict(release='20261203-electric-seams-v1', manifests_sha256=source['manifests'],
                source_readings_sha256=sha256(INPUT.read_bytes()).hexdigest(), ring=config['ring'], guard=GUARD,
                faces=config['faces'], oriented_edges=config['edges'], installations=config['installations'],
                archived_field=pointers, material_exposure_per_field_update=str(EXPOSURE),
                phase_pairs=phases, conditional_field_returns=responses, native_trials=trials)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path, help='check both mounted Level 202 cuts')
    cli.add_argument('--write', action='store_true')
    args = cli.parse_args()
    if args.write and not args.archive:
        cli.error('--write requires --archive')
    data = json.dumps(experiment(args.archive), indent=2)+'\n'
    if args.write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit('Native passage receipt changed')
    print('Verified eight guarded/unguarded release and blank arms, two inspection cadences and phase-dated replies.')
