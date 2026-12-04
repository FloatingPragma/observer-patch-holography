"""Check whether the registered Level 202 apertures admit the known low-band modes."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path

import networkx as nx

from ...row_26.agreed_records.replay import mounted_rows, enrolled_graph
from ...row_29.finite_pulse import sides, edge
from ...row_29.spatial_carrier import camera_charts
from ..radar_chords.experiment import RELEASE, require
from ..radar_chords.locality import sha
from ..radar_chords.passive_front import ARCHIVE, load, RUN_SHA


WIDE_SHA = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'


def graph(faces):
    rims = defaultdict(list)
    for i,f in enumerate(faces):
        for a,b in sides(f):
            rims[edge(a,b)].append((i,1 if a < b else -1))
    g = nx.Graph()
    g.add_nodes_from(range(len(faces)))
    boundary = set()
    for row in rims.values():
        if len(row) == 1:
            boundary.add(row[0][0])
            continue
        require(len(row) == 2 and row[0][1] == -row[1][1], 'Disagreeing oriented rim')
        a,b = (i for i,_ in row)
        require(a != b and not g.has_edge(a,b), 'Unexpected more than one shared side')
        g.add_edge(a,b)
    parts = sorted(map(len,nx.connected_components(g)),reverse=True)
    require(all(comp & boundary for comp in nx.connected_components(g)), 'A field component has no private side')
    # Cx=0 implies x=0 on a private rim and equal neighbouring coordinates.
    # Each connected component therefore has strictly positive C^T C.
    return rims,g,parts


def certificate(faces, steps=20):
    _,g,parts = graph(faces)
    diagonal = [6-len(f) for f in faces]
    require(min(diagonal) >= 0, 'Registered face outside the degree cap')
    # B=6I-C^T C. B has nonnegative integral entries, including the diagonal.
    def advance(xs):
        return [diag*xs[i]+sum(xs[j] for j in g[i]) for i,diag in enumerate(diagonal)]
    v = [1]*len(faces)
    for _ in range(steps):
        v = advance(v)
    bound = max(v)
    absent = bound < 5**steps  # ||B^steps||_infty<5^steps implies lambda_min(K)>1
    gram_over = sum(x*(6*x-y) for x,y in zip(v,advance(v),strict=True))
    gram_under = sum(x*x for x in v)
    result = {'faces':len(faces), 'components':parts, 'power':steps,
              'max_row_sum_of_B_power':bound, 'five_to_power':5**steps,
              'no_normal_mode_at_lambda_1_or_below_proved':absent}
    if not absent:
        value = Fraction(gram_over,gram_under)
        require(0 < value < 1, 'No low-frequency control mode certified')
        result['low_mode_positive_rayleigh_upper_bound_exact'] = str(value)
        result['low_mode_rayleigh_upper_bound_display'] = float(value)
    return result


def audit(archive):
    r3000, _, _, field_sha = load(archive)
    wide = archive/'level202-r7904'/'manifest.json'
    require(sha(wide) == WIDE_SHA and json.loads(wide.read_text())['release'] == RELEASE, 'Different wide release')
    _,charts = camera_charts()
    small = charts['archived_enrollment']
    wide_archive_graph = enrolled_graph(mounted_rows(archive,7904))
    rim,_,_ = graph(list(small.faces.values()))
    require(all(b in wide_archive_graph(a).values() and a in wide_archive_graph(b).values() for a,b in rim),
            'Declared archived aperture fails the mounted reciprocal comparison')
    a,b,c = (certificate(faces) for faces in (r3000,list(small.faces.values()),
                                                list(charts['all_gateway_rebooking'].faces.values())))
    require(a['no_normal_mode_at_lambda_1_or_below_proved'] and b['no_normal_mode_at_lambda_1_or_below_proved']
            and not c['no_normal_mode_at_lambda_1_or_below_proved'], 'Registered band contrast failed')
    return {'release':RELEASE, 'lamp_band_required_lambda_max':1,
            'r3000_declared':dict(a,run_sha256=RUN_SHA,field_chart_sha256=field_sha),
            'r7904_archived_enrollment':dict(b,run_sha256=WIDE_SHA),
            'r7904_rebooked_control':dict(c,base_run_sha256=WIDE_SHA),
            'scope':'Finite planar chart normal modes of the same free electric law, not full slice, open radiation or expansion.'}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--verify',action='store_true')
    opt = p.parse_args()
    result = json.dumps(audit(opt.archive),sort_keys=True,indent=2)+'\n'
    if opt.verify:
        require(result == Path(__file__).with_name('band-supply.json').read_text(), 'Band certificate differs from receipt')
        print('Verified two archived band obstructions and positive rebooked control')
    else:
        print(result,end='')
