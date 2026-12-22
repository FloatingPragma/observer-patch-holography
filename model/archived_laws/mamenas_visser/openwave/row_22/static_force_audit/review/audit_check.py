"""Independent OW22 rebuild with integer sign counts, Rodrigues rotations and raw bank reads."""
import argparse
from functools import lru_cache
import itertools
import json
import math
from pathlib import Path
import sys
import numpy as np


def run(root):
    sys.path.insert(0,str(root.resolve()))
    from model.executable_model import carrier
    base=root/'model/candidate_laws/mamenas_visser/openwave'
    old=json.loads((base/'row_22/wilson_contour/RECORDS.json').read_text())
    new=json.loads((base/'row_22/static_force_audit/RECORDS.json').read_text())
    banks=json.loads((base/'observer_metrology/booking_calibration/OW22.json').read_text())
    det_count=0
    for board in old['boards']:
        cells=str(board['cells'])
        for j,ri in enumerate(board['shells']):
            negative=True
            for lab in old['simulated_labs'].values():
                x=lab['boards'][cells][j]
                n=old['shots']
                bounds=[]
                eps=math.sqrt(math.log(2*126/.01)/(2*n))
                for t in (0,1,2):
                    a,b=x['clock_reads'][str(t)]['X']
                    assert a+b==n
                    bounds.append((max(-1,2*(a/n-eps)-1),min(1,2*(a/n+eps)-1)))
                high=bounds[0][1]*bounds[2][1]-bounds[1][0]**2
                negative &= high<0
            det_count+=negative
            assert negative==(ri['hops']>1)
    assert det_count==17
    v,edges=carrier.icosahedron_from_coordinates()
    v=v[carrier.isomorphism(carrier.CELL_SEAMS,edges)]
    eye=np.eye(3)
    @lru_cache(None)
    def rotation(i,j,s):
        axis=s*(v[i%12]+v[j%12])/4+s*s*np.cross(v[i%12],v[j%12])/8
        if np.linalg.norm(axis)<1e-15:
            return eye
        theta=-np.pi/5*np.linalg.norm(axis)
        x,y,z=axis/np.linalg.norm(axis)
        cross=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        return eye+np.sin(theta)*cross+2*np.sin(theta/2)**2*(cross@cross)
    turns=[rotation(x,y,math.sqrt(2)) for a,b in carrier.CELL_SEAMS for x,y in [(a,b),(b,a)]]
    c=(np.trace(turns[0])-1)/2
    r=(1+2*c)/3
    r2=(4*c*c+2*c-1)/5
    assert max(np.linalg.norm(t.T@t-eye) for t in turns)<1e-13
    assert max(min(np.linalg.norm(t.T-u) for u in turns) for t in turns)<1e-13
    p=8/27
    h=1-p+p*r
    pair=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    scalar=np.outer(eye.ravel(),eye.ravel())/3
    blocks=[scalar,(np.eye(9)-pair)/2,(np.eye(9)+pair)/2-scalar]
    np.testing.assert_allclose(sum(np.kron(t,t) for t in turns)/60,
                               sum(q*a for q,a in zip(blocks,[1,r,r2],strict=True)),atol=1e-14)
    mults={'trace':(1,0,0),'cyclic':(0,.5,.5),'coherent':(.5,.25,.25),'axial_pair':(1/3,0,2/3)}
    checked=0
    rates=[]
    for field,u in zip(('independent','mixed','paired'),(p*p,(p*p+p)/2,p),strict=True):
        vals=np.array([1-2*p+u+2*(p-u)*r+u*x for x in (1,r,r2)])
        np.testing.assert_allclose(vals,new['fields'][field]['eigenvalues'],atol=2e-14)
        rates.append(-math.log(vals[0]))
        for lab in new['simulated_observers'].values():
            reg=lab[field]
            for t,cnt in enumerate(reg['flags_00_01_10_11']):
                assert abs(cnt/new['shots']-[1-2*p+u,p-u,p-u,u][t])<.00045
            for obs in reg['stopped'].values():
                for label,(a,b) in obs.items():
                    name,t=label.rsplit('_',1)
                    expected=np.dot(mults[name],vals**int(t))
                    assert a+b==new['shots']
                    assert abs((a-b)/(a+b)-expected)<math.sqrt(2*math.log(2*1024/.01)/new['shots'])
                    checked+=1
            if field=='independent':
                for steps,(a,b) in reg['filled_route_one_extra_clock_per_hop_and_visit'].items():
                    assert abs((a-b)/(a+b)-vals[0]**4*h**(4*int(steps)))<.001
    @lru_cache(None)
    def posting(m):
        # Stated tracial preparation gives exact rational abundances of every
        # clipped posting. AA+BB is a single binomial count of 2m minus flags.
        counts=[0]*(m+1)
        for k,j in itertools.product(range(2*m+1),range(m+1)):
            ways=math.comb(2*m,k)*math.comb(m,j)*2**(3*m-k-j)
            counts[max(0,min(m,2*j-k))]+=ways
        assert sum(counts)==3**(3*m)
        return [(math.sqrt(2*i/m),w/3**(3*m)) for i,w in enumerate(counts)]
    @lru_cache(None)
    def end(i,j,m):
        if m=='mean':
            return eye
        return sum(w*rotation(i,j,s) for s,w in posting(m))
    def decomp(matrix):
        vals,vectors=np.linalg.eig(matrix)
        q=np.argmax(vals.real)
        return vals[q].real,np.outer(vectors[:,q],np.linalg.inv(vectors)[q]).real
    table={}
    for row in banks['studies']:
        m=row['bank']
        if m!='mean':
            assert abs(np.linalg.norm(end(0,1,m),2)-row['max_singular'])<1e-13
        coeff=[]
        for board in old['boards']:
            link=eye
            shells={e['hops']:e for e in board['shells']}
            for radius,(a,b) in enumerate(zip(board['path'],board['path'][1:]),1):
                link=rotation(*sorted((a,b)),math.sqrt(2))@link
                if radius not in shells: continue
                receipt=row['routes'][f"{board['cells']},{radius}"]
                near,far=[end(*(i%12 for i in e),m) for e in shells[radius]['clock_edges']]
                if m=='mean':
                    ee,leading=0.,1.
                else:
                    va,pa=decomp(near);vb,pb=decomp(far)
                    ee=-math.log(va*vb)
                    leading=np.trace((link@pa).T@pb@link)/3
                assert abs(ee-receipt['asymptotic_exponent'])<1e-12
                assert abs(leading-receipt['asymptotic_coefficient'])<1e-12
                coeff.append(leading)
                for t,held in receipt['holds'].items():
                    near_t=np.linalg.matrix_power(near,int(t));far_t=np.linalg.matrix_power(far,int(t))
                    predicted=np.trace((link@near_t).T@far_t@link)/3
                    assert abs(predicted-held['X'])<4e-11
                    for a,b in held['XY_axis_X_counts']:
                        assert a+b==banks['shots']
                        assert abs((a-b)/(a+b)-predicted)<math.sqrt(2*math.log(2*4096/.01)/banks['shots'])
        table[str(m)]={'max_singular':row['max_singular'],'shared_asymptotic_exponent':ee,
                       'minimum_absolute_overlap':min(map(abs,coeff)),'negative_coefficients':int(sum(c<0 for c in coeff))}
    return {'old_negative_routes':det_count,'new_static_return_banks':checked,'exact_ground_rates':rates,
            'fixed_ground_rate_ceiling':-math.log(1-2*p*(1-r)),
            'all_source_ceiling':-math.log(min(1-2*p*(1-r),1-p+p*r2)),
            'added_clock_slope':-math.log(h),'independent_booking':table}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2))
