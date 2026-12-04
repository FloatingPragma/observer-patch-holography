"""Compare thermal hypotheses against current Reciprocal Seam observer records.

Bounded primary and booked reads plus an exact replay of an existing field chart.
No new simulation. Run python -B -m model.candidate_laws.reciprocal_seam.cosmology.thermal_discriminators ARCHIVE.
"""
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from hashlib import sha256
import json
from math import log2
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..face_history import load_chart
from .field import RUN, RUN_SHA
from .settled import AUDITS, CATALOGUE, check, digest, local_disk, verified_json
from .sphere_material import archive_arrays

HERE = Path(__file__).resolve().parent


def binary_entropy(a, b):
    n = a+b
    return sum(-x/n * log2(x/n) for x in (a,b) if x) if n else 0.0


def panel(graph, rows, electric, ids, reference):
    material = rows[ids]
    fields = electric[ids]
    selected_digest = sha256(material.tobytes()+fields.tobytes()).hexdigest()
    check(selected_digest == reference['selected_material_electric_sha256'], 'Panel digest differs')
    peers = graph[ids]
    check(np.all(peers < len(graph)), 'Recorded neighbor missing')
    match = graph[peers] == ids[:,None,None]
    check(np.all(match.sum(axis=2) == 1), 'Seam lacks reciprocal orientation')
    back = match.argmax(axis=2)
    local = material[:,4:7]
    remote = rows[peers,4+back]
    status = local >> 4
    enrolled = status < 2
    check(np.array_equal(enrolled, (remote >> 4) < 2) and
          np.array_equal(local[enrolled], ((remote & 240) | ((remote & 12)>>2) | ((remote & 3)<<2))[enrolled]),
          'Facing readers did not record the same seam')
    internal = (ids[:,None]<peers) & np.isin(peers, ids) & enrolled
    strict = status == 1
    preleft = local & 3
    preright = (local>>2)&3
    check(np.all(strict[enrolled] == (np.abs(preleft.astype(int)-preright)==2)[enrolled]) and
          np.all((preleft<=2)[enrolled]) and np.all((preright<=2)[enrolled]), 'Primary guard mismatch')
    check(np.array_equal(preleft[strict],np.broadcast_to(material[:,0,None],strict.shape)[strict]) and
          np.all(np.broadcast_to(material[:,1,None],strict.shape)[strict] == 1), 'Strict loads disagree at cuts')
    primary_delta = fields[:,:3].astype(int)
    opposite_delta = electric[peers,back].astype(int)
    check(np.all(primary_delta[enrolled] == -opposite_delta[enrolled]) and np.all(primary_delta[status==0] == 0),
          'Facing primary flux sides disagree')
    strict &= internal
    orientation_counts = {tag: [int(np.count_nonzero(strict & (preleft==own) & (primary_delta==flux)))
                               for flux in (-3,0,3)] for tag,own in (('0_2',0),('2_0',2))}
    a,b = orientation_counts.values()
    strict_n = sum(a)+sum(b)
    check(strict.sum()==strict_n and a[2]==b[0]==0, 'Flux sign does not match the paired preparation orientation')
    loss = (a[1]+b[1])/strict_n*binary_entropy(a[1],b[1]) if strict_n else 0.0
    same_sector_quiet = internal & ~strict & (preleft+preright==2)
    check(np.all((preleft[same_sector_quiet]==1)&(preright[same_sector_quiet]==1)), 'Unrecorded strict pair')

    # The added bookings are after primary settlement. Require both stations
    # inside the declared panel and same facing slot, not merely an active source.
    pick = np.flatnonzero(material[:,22]==1)
    src_slot = material[pick,23]
    check(np.all(src_slot<3), 'Invalid booked slot')
    receiver = peers[pick,src_slot]
    keep = np.isin(receiver,ids)
    pick,src_slot,receiver = pick[keep],src_slot[keep],receiver[keep]
    recv_slot = back[pick,src_slot]
    sf,rf=fields[pick].astype(int),electric[receiver].astype(int)
    src_primary=sf[np.arange(len(src_slot)),src_slot]
    recv_primary=rf[np.arange(len(recv_slot)),recv_slot]
    check(np.array_equal(sf[:,7],src_slot) and np.array_equal(rf[:,7],recv_slot) and
          np.all(enrolled[pick,src_slot]) and np.array_equal(sf[:,4],src_primary) and
          np.array_equal(rf[:,4],recv_primary) and np.all(sf[:,3]+rf[:,3]==0) and
          np.all(sf[:,4]+rf[:,4]==0) and len(set(np.r_[ids[pick],receiver]))==2*len(pick),
          'Booked endpoints do not have the same enrolled link and inverse')
    delta=sf[:,3]-sf[:,4]
    check(np.array_equal(delta,rf[:,6]-sf[:,6]) and np.array_equal(delta,-(rf[:,3]-rf[:,4])),
          'Booked flux does not equal separately read charge contrast')
    conditional = {}
    for kind in (1,2):
        active = material[pick,2] == kind
        counts=Counter(int(x) for x in delta[active])
        conditional[str(kind)]={'bookings':int(active.sum()),'nonzero_outward_changes':int(np.sum(active & (delta!=0))),
                               'delta_by_charge_thirds':dict(sorted((str(k),n) for k,n in counts.items()))}
    check(sum(a['bookings'] for a in conditional.values()) == len(pick), 'Unsupported source kind')
    # Explicit energy ambiguity with the same recorded E changes and charges.
    gain = (sf[:,3]**2-sf[:,4]**2)  # twice energy difference for the zero reference only
    eligible_edges=defaultdict(list)
    for j,slot in np.argwhere(internal):
        u,v=int(ids[j]),int(peers[j,slot])
        eligible_edges[u].append(v)
        eligible_edges[v].append(u)

    def second_path(start,tip):
        prior={start:None}
        queue=deque([start])
        while queue and tip not in prior:
            u=queue.popleft()
            for v in eligible_edges[u]:
                if v not in prior and not (u==start and v==tip):
                    prior[v]=u
                    queue.append(v)
        if tip not in prior:
            return None
        path=[tip]
        while path[-1]!=start:
            path.append(prior[path[-1]])
        check(len(path)>2,'The alternative path used the booked edge')
        return path

    example=None
    # An unread reference added as a cycle preserves all absolute divergence
    # constraints and every recorded flux change. Use an even transfer when
    # possible to keep the zero-energy example integer-valued as well.
    candidates=sorted(np.flatnonzero(delta!=0),key=lambda i:abs(int(delta[i]))%2)
    for i in candidates:
        start,tip=int(ids[pick[i]]),int(receiver[i])
        cycle=second_path(start,tip)
        if cycle is None:
            continue
        p,d=int(sf[i,4]),int(delta[i])
        refs=[-p-d,-p]
        if d%2==0:
            refs.append(-p-d//2)
        differences=[{'unread_reference':str(ref),'on_stroke_energy_change':str(d*(ref+p)+Fraction(d*d,2))}
                     for ref in refs]
        example={'source_index':start,'receiver_index':tip,'return_path_of_closed_enrolled_cycle':cycle,
                 'prior_written_change':p,'booking_written_change':d,
                 'energy_contrasts_for_different_unread_references':differences}
        break
    return {'station_count':len(ids),'selected_material_electric_sha256':selected_digest,
            'internal_enrolled_seams':int(internal.sum()),
            'total_load_two_primary':{'strict':strict_n,'quiet_11_to_11':int(same_sector_quiet.sum()),
                'fixed_load_sector_coarse_labels':['02','11','20'],'same_law_11_to_02_or_20':0,
                'strict_pre_orientation_recipient_load_0_2_or_2_0_by_flux_minus3_zero_plus3':orientation_counts,
                'bits_of_pre_orientation_given_strict_material_output':round(binary_entropy(sum(a),sum(b)),9),
                'bits_of_pre_orientation_given_strict_material_output_and_primary_flux':round(loss,9)},
            'post_settlement_full_exchange_inverse':{'both_ends_recorded':len(pick),'omitted_external_receiver':int((~keep).sum()),
                'nonzero_outward_flux_changes':int((delta!=0).sum()), 'restored_prior_written_flux':len(pick),
                'charge_change_by_source_payload_1_held_2_formed':conditional,
                'two_times_zero_reference_stroke_energy_by_sign':{'negative':int((gain<0).sum()),
                    'zero':int((gain==0).sum()),'positive':int((gain>0).sum())},
                'absolute_energy_not_identified_example':example}}


def field_kick_rows(graph, rows, electric, ids):
    """Contract the measured native rim sums, without running a new field history."""
    points=set(map(int,ids))
    ring={}
    field={}
    for u in ids:
        u=int(u)
        ring[u]=[]
        for slot,v0 in enumerate(graph[u]):
            v=int(v0)
            if v not in points:
                ring[u].append((v,-1))
                continue
            t=np.flatnonzero(graph[v]==u)
            check(len(t)==1,'Comparable rim has no reverse dart')
            t=int(t[0])
            ring[u].append((v,t))
            code=int(rows[u,slot+4])>>4
            reverse=int(rows[v,t+4])>>4
            x,y=int(electric[u,slot]),int(electric[v,t])
            check(code in (0,1,3) and code==reverse and ((x,y)==(-128,-128) if code==3 else x==-y),
                  'Face has a different enrollment or facing flux')
            if u<v and code<2:
                field[u,v]=x
    vertices=set()
    changes=Counter()
    counts=Counter()
    native_faces=0
    for u in ring:
        for slot in range(3):
            initial=dart=(u,slot)
            sides=[]
            while dart[0] in ring and dart not in vertices:
                vertices.add(dart)
                a,s=dart
                b,t=ring[a][s]
                sides.append((min(a,b),max(a,b),1 if a<b else -1))
                dart=b,(t+1)%3
            if not sides or dart!=initial:
                continue
            check(len(sides) in (5,6) and len({(a,b) for a,b,_ in sides})==len(sides),'Native face does not close')
            native_faces+=1
            if any((a,b) not in field for a,b,_ in sides):
                continue
            curl=sum(sign*field[a,b] for a,b,sign in sides)
            counts[len(sides),abs(curl)]+=1
            for a,b,sign in sides:
                changes[a,b]-=sign*curl
    div=Counter()
    for (a,b),v in changes.items():
        div[a]+=v
        div[b]-=v
    curl2=sum(n*k*k for (_,k),n in counts.items())
    check(not any(div.values()) and sum(changes[e]*x for e,x in field.items())==-curl2 and
          bool(curl2)==any(changes.values()), 'One-step field identity fails')
    return {'stations':len(ids), 'eligible_enrolled_seams':len(field), 'complete_enrolled_faces':sum(counts.values()),
            'complete_native_faces_before_enrollment':native_faces,
            'nonzero_initial_curl_faces':sum(n for (_,k),n in counts.items() if k),
            'faces_by_native_size_and_abs_curl':{f'{n},{c}':v for (n,c),v in sorted(counts.items())},
            'initial_squared_curl':curl2,'nonzero_implied_first_stroke_seams':sum(v!=0 for v in changes.values()),
            'prepared_field_premise':'Use the written settled flux as E(0), set initial magnetic field to zero, declare only closed enrolled rims in this chart'}


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def linear_equation(matrix, rhs):
    """Solve a consistent finite rational system, with free coordinates set to zero."""
    rows = [[Fraction(x) for x in a]+[Fraction(b)] for a,b in zip(matrix,rhs,strict=True)]
    n=len(rows)
    w=0
    pivots=[]
    for j in range(n):
        candidates=[i for i in range(w,n) if rows[i][j]]
        if not candidates:
            continue
        i=candidates[0]
        rows[i],rows[w]=rows[w],rows[i]
        pivot=rows[w][j]
        rows[w]=[q/pivot for q in rows[w]]
        for i in range(n):
            factor=rows[i][j]
            if i!=w and factor:
                rows[i]=[a-factor*b for a,b in zip(rows[i],rows[w],strict=True)]
        pivots.append(j)
        w+=1
    check(all(not a[-1] for a in rows[w:]), 'Inconsistent projection')
    result=[Fraction(0)]*n
    for i,j in enumerate(pivots):
        result[j]=rows[i][-1]
    check(all(dot(a,result)==b for a,b in zip(matrix,rhs,strict=True)), 'Projection failed')
    return result, len(pivots)


def exact_field(archive):
    m=verified_json(archive/RUN/'manifest.json',RUN_SHA)
    folder=archive/RUN/'face-field'
    path=folder/'manifest.json'
    pin=m['files'][f'{RUN}/face-field/manifest.json']['sha256']
    chart=verified_json(path,pin)
    ticks=folder/'ticks.ndjson'
    check(digest(ticks)==m['files'][f'{RUN}/face-field/ticks.ndjson']['sha256'], 'Field readings differ from release')
    check((chart['field_step'],chart['initial_face_field'],chart['denominator'])==('1/3',0,'9^tick'),
          'Incorrect chart initial data')
    seams={(int(a),int(b)): i for i,(a,b,_) in enumerate(chart['chart_edges_and_initial_outward_thirds'])}
    init = [int(v) for _,_,v in chart['chart_edges_and_initial_outward_thirds']]
    independent_edges,independent_faces,native_meta=load_chart(archive/RUN/'material')
    check(independent_edges==dict(zip(seams,init,strict=True)) and
          independent_faces==[list(map(int,f)) for f in chart['declared_faces_by_offset']] and
          all(native_meta[k]==m['files'][f'{RUN}/material/{f}']['sha256'] for k,f in
              [('geometry_receipt_sha256','geometry.json'),('electric_summary_sha256','electric-summary.json'),
               ('material_summary_sha256','summary.json')]), 'Published field chart differs from independently walked native faces')
    boundary = []
    trans=[[] for _ in seams]
    for i, face in enumerate(chart['declared_faces_by_offset']):
        loop=list(map(int,face))
        check(len(loop)==len(set(loop)),'Repeated point on a rim')
        f=[]
        for a,b in zip(loop,loop[1:]+loop[:1],strict=True):
            k,d=seams[(min(a,b),max(a,b))],1 if a<b else -1
            f.append((k,d))
            trans[k].append((i,d))
        boundary.append(f)
    C=lambda edge: [sum(sign*edge[k] for k,sign in f) for f in boundary]
    Ct=lambda face: [sum(sign*face[k] for k,sign in f) for f in trans]
    initial_curl=C(init)
    gram=[]
    for i in range(len(boundary)):
        normal=[int(i==j) for j in range(len(boundary))]
        gram.append(C(Ct(normal)))
    coefficients, rank=linear_equation(gram,initial_curl)
    dynamic_energy=dot(coefficients,initial_curl)/2
    pm=Ct(coefficients)
    static=[a-b for a,b in zip(init,pm,strict=True)]
    check(not any(C(static)) and dot(pm,static)==0, 'Projection is not orthogonal')
    full=Fraction(dot(init,init),2)
    check(dynamic_energy==dot(pm,pm)/2 and full==dynamic_energy+dot(static,static)/2,
          'Projected energy contradicts edge reading')
    receivers=[seams[tuple(map(int,p))] for p in chart['receivers_by_offset']]
    a=init.copy()
    b=[0]*len(boundary)
    scaling=1
    seen=0
    receiver_nonzero_late=[0]*len(receivers)
    receiver_frames=[]
    initial_energy2=dot(init,init)
    with ticks.open() as input:
        for n,line in enumerate(input):
            row=json.loads(line)
            at=[a[k] for k in receivers]
            check(row['tick']==n and at==[int(x,16) for x in row['outward_numerators_hex']] and
                  [-x for x in at]==[int(x,16) for x in row['peer_numerators_hex']], 'Receiver replay failed')
            receiver_frames.append(at)
            seen+=1
            if n>chart['ticks']-500:
                receiver_nonzero_late=[old+int(x!=0) for old,x in zip(receiver_nonzero_late,at,strict=True)]
            ca=C(a)
            check(dot(a,a)+9*dot(b,b)-dot(b,ca)==initial_energy2*scaling**2, 'Staggered field energy changed')
            if n<chart['ticks']:
                bn=[9*v-w for v,w in zip(b,ca,strict=True)]
                an=[9*v+w for v,w in zip(a,Ct(bn),strict=True)]
                a,b,scaling=an,bn,9*scaling
    check(seen==chart['ticks']+1,'Incomplete field history')
    # Independently walk back from the final record with only that field again
    # and the inverse rule. This also checks all collected receiver frames.
    for expected in reversed(receiver_frames[:-1]):
        a0=[v-w for v,w in zip(a,Ct(b),strict=True)]
        check(all(v%9==0 for v in a0),'Backward electric scale is nonintegral')
        a=[v//9 for v in a0]
        b0=[v+w for v,w in zip(b,C(a),strict=True)]
        check(all(v%9==0 for v in b0),'Backward magnetic scale is nonintegral')
        b=[v//9 for v in b0]
        check([a[k] for k in receivers]==expected,'Reverse field reading disagrees')
    check(a==init and not any(b),'Inverse failed to restore whole initial chart')
    return {'run':RUN,'manifest_sha256':RUN_SHA,'field_manifest_sha256':pin,
            'ticks_sha256':m['files'][f'{RUN}/face-field/ticks.ndjson']['sha256'], 'field_ticks':seen-1,
            'faces':len(boundary),'curl_rank':rank,'seams':len(seams),'receiver_pairs_checked':seen*len(receivers),
            'matched_raw_initial_chart':True, 'energy_checks_exact':seen,'inverse_checks_exact':seen-1,'initial_squared_curl':dot(initial_curl,initial_curl),
            'staggered_energy_in_squared_thirds':str(full),'staggered_curl_channel_energy_exact':str(dynamic_energy),
            'staggered_curl_channel_energy':round(float(dynamic_energy),9), 'staggered_static_energy':round(float(full-dynamic_energy),9),
            'staggered_curl_channel_share':round(float(dynamic_energy/full),9),
            'nonzero_readings_in_final_500_frames_by_receiver':receiver_nonzero_late,
            'clock':'Field integration ticks of one declared source-free chart only'}


def analyze(archive):
    audits=verified_json(archive/'audits.json',AUDITS)
    catalogue=verified_json(archive/'catalogue.json',CATALOGUE)
    baseline=json.loads((HERE/'settled.json').read_text())
    kernels={k:digest(HERE.parent/'coupled'/f) for k,f in (('native_kernel_sha256','coupled_run.cpp'),('electric_kernel_sha256','electric_run.cpp'))}
    check(audits['release']==catalogue['release']==baseline['release']==RELEASE, 'Release mismatch')
    out={}
    for run,pin in audits['verified_manifests_sha256'].items():
        m=verified_json(archive/run/'manifest.json',pin)
        ref=baseline['runs'][run]
        check(m['release']==RELEASE and m['run']==run and ref['manifest_sha256']==pin==
              catalogue['runs'].get(run,{}).get('manifest_sha256',pin) and all(m[k]==v for k,v in kernels.items()), 'Wrong law')
        gkey=f'{run}/material/geometry.json'
        geom=verified_json(archive/gkey,m['files'][gkey]['sha256'])
        arrays=archive_arrays(archive,m)
        graph,rows,electric=[arrays[k] for k in ('neighbors.u32','rows.u8','electric.i8')]
        expected=ref['material_contacts']
        radius=expected['gateway_radius']
        ids=local_disk(graph,geom.get('center_index',0),radius,arrays.get('core-mask.u8'))
        result=panel(graph,rows,electric,ids,expected)
        matched=local_disk(graph,geom.get('center_index',0),10,arrays.get('core-mask.u8'))
        result['matched_radius10_field_readiness']=field_kick_rows(graph,rows,electric,matched)
        if radius is None:
            whole=field_kick_rows(graph,rows,electric,ids)
            check(whole['complete_native_faces_before_enrollment']==len(ids)//2+2, 'Whole native sphere Euler check failed')
            result['whole_small_sphere_field_readiness']=whole
        if radius is None:
            counts=ref['whole_sphere_electric_census']
            events=result['post_settlement_full_exchange_inverse']
            check(events['both_ends_recorded']==counts['booked_swaps'] and
                  events['nonzero_outward_flux_changes']==counts['nonzero_booked_transfers'] and
                  result['total_load_two_primary']['strict']==counts['strict_seams'], 'Independent complete-sphere ledger differs')
        result.update({'manifest_sha256':pin,'seed':m['seed'],'observer':ref['receiver'],'gateway_radius':radius})
        out[run]=result
    # Aperture checks concern the same central station and native evidence,
    # even though raw indices of the same observed booking differ.
    ref=out['level202-r7904']
    for run in ('level202-r2582','level202-r3000'):
        r=out[run]
        check(ref['total_load_two_primary']==r['total_load_two_primary'] and
              ref['selected_material_electric_sha256']==r['selected_material_electric_sha256'] and
              ref['matched_radius10_field_readiness']==r['matched_radius10_field_readiness'] and
              all(r['post_settlement_full_exchange_inverse'][k]==v for k,v in ref['post_settlement_full_exchange_inverse'].items()
                  if k!='absolute_energy_not_identified_example'),'Nested measurements differ')
    return {'release':RELEASE,'catalogue_sha256':CATALOGUE,'audits_sha256':AUDITS,**kernels,
            'runs':out,'source_free_field_chart':exact_field(archive)}


def draw(results, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    runs=[(n,v) for n,v in results['runs'].items() if n not in ('level202-r2582','level202-r3000')]
    labels=[n.removeprefix('level').split('-')[0] for n,_ in runs]
    positions=range(len(runs))
    fig, axes=plt.subplots(1,2,figsize=(9.4,4.2),layout='constrained')
    fig.set_facecolor('#071115')
    for ax in axes:
        ax.set_facecolor('#071115')
        ax.spines[['top','right']].set_visible(False)
        ax.spines[['left','bottom']].set_color('#65848a')
        ax.yaxis.label.set_color('#c1d3d6')
        ax.xaxis.label.set_color('#c1d3d6')
        ax.tick_params(colors='#c1d3d6')
        ax.grid(axis='y',color='#29424a',linewidth=.5)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_xticks(positions,labels)
        ax.set_xlabel('Refinement level')
    book=[v['post_settlement_full_exchange_inverse'] for _,v in runs]
    field=[v['matched_radius10_field_readiness'] for _,v in runs]
    left=[v['nonzero_outward_flux_changes']/v['both_ends_recorded'] for v in book]
    right=[v['nonzero_initial_curl_faces']/v['complete_enrolled_faces'] for v in field]
    colors=['#7dc6ff' if n not in ('level15-patch','level202-r7904') else '#ffbe72' for n,_ in runs]
    axes[0].bar(positions,left,color=colors,width=.68)
    axes[1].bar(positions,right,color=colors,width=.68)
    for i,(n,v) in enumerate(runs):
        p=book[i]; q=field[i]
        for ax,share,x,y in ((axes[0],left[i],p['nonzero_outward_flux_changes'],p['both_ends_recorded']),
                             (axes[1],right[i],q['nonzero_initial_curl_faces'],q['complete_enrolled_faces'])):
            ax.annotate(f'{x}/{y}',(i,share),xytext=(0,5),textcoords='offset points',ha='center',
                        color='#e7f5f4',size=7,rotation=55)
    axes[0].set(ylim=(0,1),ylabel='Share of paired bookings with flux response')
    axes[1].set(ylim=(0,.225),ylabel='Share of enrolled rims with nonzero curl')
    axes[0].set_title('A booked probe still gets a reply',color='#e7f5f4',loc='left',size=11)
    axes[1].set_title('Some settled charts would start moving',color='#e7f5f4',loc='left',size=11)
    fig.savefig(path,dpi=160)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    opt=parser.add_mutually_exclusive_group()
    opt.add_argument('--write',action='store_true')
    opt.add_argument('--verify',action='store_true')
    parser.add_argument('--figure',type=Path)
    args=parser.parse_args()
    result=analyze(args.archive)
    if args.figure:
        draw(result,args.figure)
    path=HERE/'thermal_discriminators.json'
    if args.verify:
        check(result==json.loads(path.read_text()),'Published thermal receipt differs')
        print('Verified 11 thermal-discriminator panels and the Level 202 reversible field chart.')
    elif args.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    else:
        print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
