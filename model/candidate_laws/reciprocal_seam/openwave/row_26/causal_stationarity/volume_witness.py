"""Exact volume and independent ruler comparisons on the saved Level 202 order."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from ....observer_tests.causality.causal_reading import PLACEMENT, RESULT, run as causal

HERE=Path(__file__).resolve().parent

# Polynomials in u=x/R, most local tests use only their roots.
def multiply(a, b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def power(a, n):
    out=[Q(1)]
    for _ in range(n):
        out=multiply(out,a)
    return out


def at(a, x):
    return sum(v*x**i for i,v in enumerate(a))


def integral(a, lo, hi):
    return sum(v*(hi**(i+1)-lo**(i+1))/(i+1) for i,v in enumerate(a))


def measure(archive):
    chart=json.loads(PLACEMENT.read_bytes())
    if archive is not None:
        actual=json.loads(json.dumps(causal(archive)))
        assert actual==json.loads(RESULT.read_bytes())
    data=json.loads(RESULT.read_bytes())
    lift=chart['nonplanar_order_witness']
    pts=defaultdict(list)
    for event,(t,x,y) in zip(chart['events_in_coordinate_order'],
                             chart['flat_two_space_one_time_coordinates_t_x_y'], strict=True):
        owner,k=event
        z=lift['chosen_z_chart_units'] if owner==lift['owner_given_nonzero_z'] else 0
        pts[owner].append((k,t,x,y,z))
    centre=data['centre_offset']
    ends=pts[centre][0],pts[centre][-1]
    assert ends[0][2:]==ends[1][2:]==(0,0,0)
    R=Q(ends[1][1]-ends[0][1],2)
    ts=(ends[1][1]+ends[0][1])//2
    roots=sorted({Q(p[0][2])/R for p in pts.values()})
    assert len(roots)==6 and all(-1<x<1 for x in roots)
    assert all(len({p[2:] for p in ps})==1 for ps in pts.values())

    # Select a smooth positive conformal comparison over the recorded diamond.
    # No fit to a source, area, projected volume or stress goes into this profile.
    p=[Q(1)]
    for root in roots:
        scale=1+abs(root)
        p=multiply(p,power([-root/scale,1/scale],2))
    # Set the comparison at one named coordinate rim, not at a fitted mark.
    omega=[c/(4*at(p,Q(-1))) for c in p]
    omega[0]+=1
    assert at(omega,Q(-1))==Q(5,4)
    derivative=[(i+1)*x for i,x in enumerate(omega[1:])]
    assert all(at(omega,x)==1 and at(derivative,x)==0 for x in roots)
    assert all(-1<u<1 for u in (Q(ps[0][2])/R for ps in pts.values()))

    # Identical null routes, causal diamonds and local static clock rates:
    # g_+ = Omega^2 g_0, Omega>0 and Omega=1 on each observed station line.
    # At the midpoint, the fixed coordinate diamond has cross-sectional weight
    # pi R^3 (1-u^2). In spacetime it has weight pi R^4
    # [2/3 - 2u^2 + (4/3)|u|^3]. Ratios cancel pi and R.
    def spatial(a):
        return integral(multiply(a,[1,0,-1]),Q(-1),Q(1))
    def spacetime(a):
        return sum(integral(multiply(a,[Q(2,3),0,-2,s*Q(4,3)]),lo,hi)
                   for s,lo,hi in [(-1,Q(-1),Q(0)),(1,Q(0),Q(1))])
    assert spatial([Q(1)])==Q(4,3)
    assert spacetime([Q(1)])==Q(2,3)
    spatial_ratio=spatial(power(omega,3))/spatial([Q(1)])
    spacetime_ratio=spacetime(power(omega,4))/spacetime([Q(1)])
    boundary_ratio=integral(power(omega,2),Q(-1),Q(1))/2

    target=lift['owner_given_nonzero_z']
    v=pts[target][0][2:]
    assert v==(75,0,40)
    t=Q(v[0])/R
    norm=isqrt(sum(x*x for x in v))
    assert norm**2==sum(x*x for x in v)
    ruler_ratio=integral(omega,Q(0),t)/t
    rim_ruler_ratio=integral(omega,Q(-1),Q(0))
    assert min(spatial_ratio,spacetime_ratio,boundary_ratio,ruler_ratio,rim_ruler_ratio)>1

    def reading(a):
        return {'ratio_exact':str(a),'percent_increase':float(100*(a-1))}
    return {
        'release':data['release'],'manifests_sha256':data['manifest_sha256'],
        'causal_deposit_sha256':sha256(RESULT.read_bytes()).hexdigest(),
        'order_placement_sha256':sha256(PLACEMENT.read_bytes()).hexdigest(),
        'endpoint_records':[[centre,ends[0][0]],[centre,ends[1][0]]],
        'midpoint_chart_time':ts,'station_lines_with_equal_local_clock_rates':len(pts),
        'pair_relations_preserved_by_conformal_map':data['nonplanar_chart']['pairs'],
        'distinct_station_abscissas_over_R':list(map(str,roots)),
        'conformal_profile':'Omega(u)=1+P(u)/(4 P(-1)), P(u)=product_i (u-u_i)^2',
        'common_coordinate_diamond':{
            'midpoint_proper_volume':reading(spatial_ratio),
            'proper_four_volume':reading(spacetime_ratio),
            'midpoint_boundary_proper_area':reading(boundary_ratio),
        },
        'fixed_track_control':{'from':centre,'to':target,'flat_length':norm,
            'same_marked_track_proper_length':reading(ruler_ratio)},
        'rim_track_control':{'from':centre,'to_chart_point':[-int(R),0,0],'flat_length':int(R),
            'same_marked_track_proper_length':reading(rim_ruler_ratio)},
        'scope':'Two smooth completions of a finite recorded causal interval. Neither is selected here as the physical metric. No identification with the separate two-birth aperture.',
    }

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    text=json.dumps(measure(args.archive),indent=2)+'\n'
    if args.verify:
        assert text==(HERE/'volume-witness.json').read_text()
        print('Verified the same named causal diamond and different proper volumes and ruler readings.')
    else:
        print(text,end='')
