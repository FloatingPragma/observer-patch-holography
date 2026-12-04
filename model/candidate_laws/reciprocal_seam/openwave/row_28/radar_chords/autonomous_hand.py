"""A single owner reads a passive return and an autonomous field phase."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import networkx as nx

from ....electric import ElectricField
from ...row_26.agreed_records.replay import mounted_rows, enrolled_graph
from ...row_29.spatial_carrier import camera_charts, prepare_wave, source
from ...row_29.finite_pulse import sides, edge, STEP
from .experiment import RELEASE, require
from .locality import sha
from .passive_front import ARCHIVE, first


SHA = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'
CENTRE, UP, DOWN = (0,6), (-1,6), (0,5)
PAIRS = (((1,6),(0,7)), ((2,6),(0,8)), ((3,6),(0,9)))
FACES = (CENTRE, *(p for pair in PAIRS for p in pair), (1,7), UP, DOWN)
OWNER = 1557806849
SIGNAL_A, SIGNAL_B, HAND = (OWNER,1557806466), (OWNER,1557806851), (OWNER,1557806860)
STATES = ((0,0),(0,1),(1,0),(1,1),(-1,1))


def aperture(archive):
    manifest = archive/'level202-r7904'/'manifest.json'
    require(sha(manifest) == SHA and json.loads(manifest.read_text())['release'] == RELEASE,
            'Different wide electric release')
    _, charts = camera_charts()
    full = charts['archived_enrollment']
    faces = {p:full.faces[p] for p in FACES}
    rims = {p:{edge(a,b) for a,b in sides(f)} for p,f in faces.items()}
    edges = sorted(set.union(*rims.values()))
    peers = enrolled_graph(mounted_rows(archive, 7904))
    require(all(b in peers(a).values() and a in peers(b).values() for a,b in edges), 'Different mounted enrollment')
    g = nx.Graph()
    g.add_nodes_from(FACES)
    g.add_edges_from((a,b) for a in FACES for b in FACES if a != b and rims[a] & rims[b])
    require(set(p for p in FACES if edge(*HAND) in rims[p]) == {UP,DOWN}, 'Clock seam does not share its two volumes')
    require(all(edge(*s) in rims[CENTRE] for s in (SIGNAL_A,SIGNAL_B)), 'Signal seams do not share the source')
    require(set(g[UP]) == {CENTRE,DOWN} and set(g[DOWN]) == {CENTRE,UP}, 'Hand not shutter invariant')
    park, stocks, routes, _ = source(full)
    starts = {(tag, oscillator): prepare_wave(full, park, stocks, routes, {CENTRE:tag,UP:oscillator,DOWN:-oscillator})
              for tag,oscillator in STATES}
    return faces, edges, g, starts


def readings(faces, edges, prepared, off):
    part = [f for p,f in faces.items() if p not in off]
    field = {k:ElectricField(edges, {e:w.read(*e) for e in edges}, faces=part) for k,w in prepared.items()}
    expect = field[0,0].divergence()

    result = []
    for _ in range(12):
        taps = (SIGNAL_A,SIGNAL_B,HAND)
        strips = {k:[f.read(*s) for s in taps] for k,f in field.items()}
        require(all(f.read(*s[::-1]) == -strips[k][i] and f.divergence() == expect
                    for k,f in field.items() for i,s in enumerate(taps)), 'Reciprocity or Gauss mismatch')
        raw = {k:((y-x)/2,z) for k,(x,y,z) in strips.items()}
        diff = lambda a,b,i: raw[a][i]-raw[b][i]
        for i in (0,1):
            require(diff((1,1),(0,1),i) == diff((1,0),(0,0),i) == -diff((-1,1),(0,1),i), 'Tag split failed')
            require(diff((1,1),(1,0),i) == diff((0,1),(0,0),i), 'Clock split failed')
        require(diff((1,1),(1,0),0) == 0 and diff((1,1),(0,1),1) == 0, 'Hand and signal are not independent')
        result.append((diff((1,1),(0,1),0)/3, raw[1,1][1]))
        for f in field.values():
            f.step(STEP)
    return result


def clock_table():
    prev, now = Q(1), Q(1)
    pairs = []
    for _ in range(12):
        pairs.append((prev,now))
        prev, now = now, Q(11,9)*now-prev
    require(len(set(pairs)) == len(pairs), 'Native clock phase aliases in the declared window')
    return {p:i for i,p in enumerate(pairs)}


def audit(archive):
    faces, edges, g, starts = aperture(archive)
    baseline = readings(faces,edges,starts,set())
    raw = [x for _,x in baseline]
    require(raw[:3] == [-6,-1,Q(46,9)], 'Opening raw hand calibration changed')
    swing = (raw[1]-raw[0])/Q(-7,9)
    offset = raw[0]-swing
    table = clock_table()
    def phase_pairs(records):
        x = [Q(1), *((x-offset)/swing for _,x in records)]
        return list(zip(x[:-1],x[1:],strict=True))
    captured = phase_pairs(baseline)
    require(list(table) == captured, 'Field clock differs from its independent recurrence')
    results = []
    for a,b in PAIRS:
        arms = [readings(faces,edges,starts,s) for s in ({a},{b},{a,b})]
        require(all(phase_pairs(arm) == captured for arm in arms), 'The reflector changes the field clock')
        raw = [u for u,_ in baseline]
        ra, rb, rab = ([v for v,_ in arm] for arm in arms)
        words = [[u-v for u,v in zip(raw,ra,strict=True)], [u-v for u,v in zip(raw,rb,strict=True)],
                 [u-v-w+z for u,v,w,z in zip(raw,ra,rb,rab,strict=True)]]
        chosen = [first(word) for word in words]
        require(all(i is not None for i in chosen), 'No detected response')
        # The clock decoder receives the two signed hand observations only.
        stamps = [captured[i] for i in chosen]
        n,m,t = (table[stamp] for stamp in stamps)
        d = lambda u,v: nx.shortest_path_length(g,u,v)
        require(n == 2*d(CENTRE,a) and m == 2*d(CENTRE,b) and t == d(CENTRE,a)+d(a,b)+d(b,CENTRE),
                'Passive front disagrees with graph control')
        results.append({'prepared_faces': [a,b], 'decoded_hand_ticks': [n,m,t],
                        'latched_hand_pairs': [[str(x),str(y)] for x,y in stamps],
                        'leading_normalized_signed_words': [str(word[i]) for word,i in zip(words,chosen,strict=True)],
                        'subtracted_cross_ticks': t-Q(n+m,2)})
    require([o['subtracted_cross_ticks'] for o in results] == [1,2,4], 'Held flat control failed to separate')
    for o in results:
        o['subtracted_cross_ticks'] = str(o['subtracted_cross_ticks'])
    return {'release': RELEASE, 'manifest_sha256': SHA, 'owner': OWNER, 'signal_seams':[SIGNAL_A,SIGNAL_B],
            'field_clock_seam':HAND, 'enrolled_seams':len(edges), 'chart_roles':FACES,
            'phase_cosine_per_step': '11/18', 'launch_hand_pair': ['1','1'], 'raw_hand_readings':[str(x) for x in raw],
            'raw_hand_swing_and_offset': [str(swing),str(offset)], 'records':results,
            'scope':'Matched local signed field contrasts. Autonomous phase, no physical proper tick or optical ray claimed.'}


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--archive',type=Path,default=ARCHIVE)
    args.add_argument('--verify',action='store_true')
    opt = args.parse_args()
    output = json.dumps(audit(opt.archive),indent=2,sort_keys=True)+'\n'
    if opt.verify:
        require(output == Path(__file__).with_name('autonomous-hand.json').read_text(), 'Native field hand replay differs')
        print('Verified autonomous field hand and passive returns')
    else:
        print(output,end='')
