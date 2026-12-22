"""Independent count-only reductions with simultaneous binomial coverage."""
import argparse
import json
import hashlib
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
LIMIT=math.log(2*131072/.01)


def insist(ok,reason):
    if not ok:raise ValueError(reason)


def divergence(x,y):
    if x==y:return 0.
    if y==0 or y==1:return math.inf
    return ((x*math.log1p((x-y)/y) if x else 0.)+
            ((1-x)*math.log1p((y-x)/(1-y)) if x!=1 else 0.))


def interval(k,n):
    """Inversion of the two binomial Chernoff tails with a familywise union bound."""
    insist(0<=k<=n and n>0,'lost original trials')
    x=k/n
    if x==0:return 0.,-math.expm1(-LIMIT/n)
    if x==1:return math.exp(-LIMIT/n),1.
    bounds=[]
    for left,right,up in ((0.,x,False),(x,1.,True)):
        for _ in range(60):
            mid=(left+right)/2
            if (divergence(x,mid)*n>LIMIT)==up:right=mid
            else:left=mid
        bounds.append(left if not up else right)
    return bounds


def work(arr,base,edges):
    c=interval(arr[-1],sum(arr))
    out=[]
    for v in c:
        for lo in base[0]:
            for hi in base[1]:
                insist(hi>lo,'uncalibrated link energy')
                out.append(edges*(v-lo)/(hi-lo))
    # Original sample probabilities are published on a fixed 10^-12 grid.
    guard=edges*12e-12/(base[1][0]-base[0][1])
    return [max(0.,min(out)-guard),min(edges,max(out)+guard)]


def rate(s):
    return s[0]/sum(s)


def signed(bins):
    n=sum(bins[:2]);c=interval(bins[0],n)
    return [2*rate(bins[:2])-1,2*c[0]-1,2*c[1]-1]


def analyse(data,mutate=False):
    out={};endpoint=math.pi/2
    for lab,bank in data['stations'].items():
        w=bank['writer'];hots=bank['hardware'];comp=w['contacts']
        if mutate:comp={**comp,'charged_neutral':comp['parked_charge']}
        source=comp['charged_neutral']['original'][0]['sharp_minus_plus']
        lower=interval(source[0],sum(source))[0]
        insist(lower>.999999,'a material visitor did not write the measured link')
        neutral=comp['neutral_neutral']['original'][0]['sharp_minus_plus'];double=comp['charged_charged']['original'][0]['sharp_minus_plus']
        insist(max(interval(b[0],sum(b))[1] for b in (neutral,double))<1e-6,'the neutral or fused source wrote flux')
        tracial=comp['tracial_charge']['original'][0]['sharp_minus_plus']
        insist(interval(tracial[0],sum(tracial))[0]>.997,'tracial visitor lost its response')
        expect=[0,1,0,1]
        for i,nom in enumerate(expect):
            c=hots['one_two_three_like_charge_final_minus_plus'][str(i)];b=interval(c[0],sum(c))
            insist(b[0]>.999999 if nom else b[1]<1e-6,'two- or three-source fusion changed')
        dephase=w['dephased_charged_minus_plus'];insist(interval(dephase[0],sum(dephase))[0]<=.5<=interval(dephase[0],sum(dephase))[1],'dephased control')
        for src in ('neutral_neutral','charged_neutral'):
            for setting in ('active','park'):
                signs=hots['receiver'][src+'/'+setting]['field_receiver_00_01_10_11']
                expected=0 if src.startswith('neutral') else 1 if setting=='active' else 2
                insist(interval(signs[expected],sum(signs))[0]>.999999,'independent receiver lost the donor')
        clks={}
        for name,m in bank['meter'].items():
            if name not in ('balanced','inverse','park'):continue
            for k,t in m['parity_raw_XY_by_working_links'].items():
                if name=='park':continue
                X=signed(t['X']);Y=signed(t['Y'])
                # Conventions follow the stored circular analyzer; infer the sign
                # from the emitted probabilities and the actual independent hand.
                theta=m['relative_eigenphase']*int(k)
                for triple,target in [(X,math.cos(theta)),(Y,math.sin(theta))]:
                    insist(triple[1]-1e-5<=target<=triple[2]+1e-5,'material work Ramsey inconsistency')
                clks[name+'/'+k]=[X[0],Y[0],sum(t['X'][:2]),sum(t['Y'][:2])]
        geo={}
        for cells,b in bank['boards'].items():
            edges=len(data['geometry'][cells]['edges'])
            h=b['held_work'];den=h['original_work_starts_per_setting']
            base=[interval(c[-1],sum(c)) for c in h['even_odd_raw_work_calibrations']]
            boxes={}
            for r,a in h['distances'].items():
                d=int(r);p=work(a['minimum']['work_original'],base,edges)
                det=work(a['same_ends_plus_one_closed_loop']['work_original'],base,edges)
                restored=work(a['undo_loop']['work_original'],base,edges)
                scr=work(a['released_auxiliary_screens_the_pins']['work_original'],base,edges)
                hot=work(a['cycle_hot_equilibrium_work'],base,edges)
                cut=work(a['same_motion_parked_coupling'],base,edges)
                for key in ('minimum','same_ends_plus_one_closed_loop','undo_loop','released_auxiliary_screens_the_pins','fusion_by_retrace'):
                    insist(sum(a[key]['work_original'])==den,'local return readiness was dropped')
                insist(p[0]<=d<=p[1] and restored[0]<=d<=restored[1] and scr[1]<.01 and cut[1]<.01,'held energy/changed matter control')
                insist(det[0]>p[1] and hot[0]<=edges/2<=hot[1],'face detour or hot sector failed')
                boxes[d]=p
            steps=[[boxes[i+1][0]-boxes[i][1],boxes[i+1][1]-boxes[i][0]] for i in range(len(boxes)-1)]
            insist(all(l>.92 and r<1.08 for l,r in steps),'one-unit held work increment not resolved')
            tr=b['source_transport'];steps32=tr['stops']['32'];c=steps32['gauss_agree_disagree_unresolved']
            gl=interval(c[0],sum(c));cut=steps32['uncoupled_agree_disagree']
            insist(gl[0]>.99 and interval(cut[0],sum(cut))[1]<.10,'arriving matter fails the bulk Gauss comparison')
            raw=tr['transposition_dispositions_by_stock'];successful=sum(sum(v[-2:]) for v in raw.values())
            insist(successful==tr['total_transpositions_including_idle_offers'],'missing physical moves')
            geo[cells]={'joint_gauss_originals':c,'lower_Gauss':gl[0],'uncoupled_Gauss':cut,
                        'diameter':max(boxes),'work_at_diameter':boxes[max(boxes)],
                        'all_consecutive_work_increments_enclosure':[min(a for a,_ in steps),max(b for _,b in steps)],
                        'raw_routing_offers':sum(sum(v) for v in raw.values()),'audited_material_transpositions':successful}
        for r,b in bank['finite20_closed_face_bath'].items():
            hist=b['exact_histogram_all_fields'];insist(sum(hist)==2048 and min(i for i,v in enumerate(hist) if v)==int(r),'complete enumerated sector')
            for t in b['thermal'].values():
                for s in t['direct_from_actual_charged_route']:
                    h=s['histogram'];obs=sum(i*n for i,n in enumerate(h))/sum(h)
                    delta=30*math.sqrt(LIMIT/(2*sum(h)))
                    insist(abs(obs-s['exact_finite_mean'])<=delta,'independent finite face bath')
        out[lab]={'native_single_visitor_odd_lower':lower,'untuned_tracial_odd':rate(tracial),'parity_phase_originals':clks,'spatial':geo}
    return {'simultaneous_confidence':.99,'number_of_reserved_tests':131072,'station':out}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    for k in ('write','check','mutate'):group.add_argument('--'+k,action='store_true')
    a=p.parse_args();path=HERE/'RECORDS.json'
    try:out=analyse(json.loads(path.read_bytes()),a.mutate)
    except ValueError as e:raise SystemExit('Readout rejected: '+str(e)) from None
    out['records_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    stored=HERE/'INFERENCE.json';text=json.dumps(out,indent=1,sort_keys=True)+'\n'
    if a.write:stored.write_text(text)
    if a.check and stored.read_text()!=text:raise SystemExit('Count read differs from stored inference')
    print('Native writer, work receiver and all held separations pass the count read.')


if __name__=='__main__':main()
