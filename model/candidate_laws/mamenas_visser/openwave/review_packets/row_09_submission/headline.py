"""Bounded standard-library recount of actual neutral, light native ejecta."""
import argparse
import cmath
import hashlib
import itertools
import json
import math
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent


def require(value,message):
    if not value:raise ValueError(message)


def near(a,b,tolerance=4e-9):
    require(math.isfinite(a) and math.isfinite(b) and abs(a-b)<=tolerance,f'Record mismatch: {a} versus {b}')


def flat(value):
    return [x for v in value for x in flat(v)] if isinstance(value,list) else [value]


def valid_counts(values):
    counts=flat(values);require(all(type(x) is int and x>=0 for x in counts),'Invalid count');return counts


def signed_error(n,family):return math.sqrt(2*math.log(2*family/.01)/n)+1e-12


def interval(k,n):
    r=math.sqrt(math.log(2*16384/.01)/(2*n))+2e-12
    return [max(0.,k/n-r),min(1.,k/n+r)]


def sub(a,b):return [a[0]-b[1],a[1]-b[0]]
def scale(a,c):return sorted([c*a[0],c*a[1]])


def read(component):return json.loads((HERE/'evidence'/component/'results.json').read_text())


def integrity():
    lines=(HERE/'MANIFEST.sha256').read_text().splitlines();names=[]
    for line in lines:
        digest,name=line.split('  ',1);path=(HERE/name).resolve();names.append(name)
        require(path.is_relative_to(HERE) and path.is_file(),'Invalid manifest path')
        require(hashlib.sha256(path.read_bytes()).hexdigest()==digest,'Manifest mismatch: '+name)
    require(len(names)==len(set(names)),'Duplicate manifest name')
    version=json.loads((HERE/'SOURCE_VERSION.json').read_text())
    mapping=json.loads((HERE/'SOURCE_MAP.json').read_text())
    for local,original in mapping['evidence'].items():
        require(original in version['files'],'Active evidence absent from nominated source: '+original)
        require(hashlib.sha256((HERE/local).read_bytes()).hexdigest()==version['files'][original],'Evidence differs from nominated source: '+original)
    for local,record in mapping.get('historical_evidence',{}).items():
        require(not record['active_source_A'],'Historical pilot mislabeled as active source')
        require(hashlib.sha256((HERE/local).read_bytes()).hexdigest()==record['sha256'],'Historical pilot custody mismatch')
    for local,record in mapping.get('context_snapshots',{}).items():
        require(not record['active_source_A'],'Policy context mislabeled as runtime source')
        require(hashlib.sha256((HERE/local).read_bytes()).hexdigest()==record['sha256'],'Policy-context custody mismatch')
    for original,digest in mapping['dependency_hashes'].items():
        require(hashlib.sha256((HERE/'dependencies'/original).read_bytes()).hexdigest()==digest,'Dependency custody mismatch: '+original)
        require(original in version['files'],'Active runtime dependency absent from nominated source: '+original)
        require(digest==version['files'][original],'Dependency differs from nominated source: '+original)
    reviews=0
    for path in (HERE/'evidence').glob('*/REVIEW.json'):
        review=json.loads(path.read_text())
        for name,digest in review['source_hashes'].items():
            require(hashlib.sha256((path.parent/name).read_bytes()).hexdigest()==digest,'Stale component review: '+name)
        for name,digest in review.get('dependency_hashes',{}).items():
            require(hashlib.sha256((HERE/'dependencies'/name).read_bytes()).hexdigest()==digest,'Stale dependency: '+name)
        require(hashlib.sha256((path.parent/'REVIEW.md').read_bytes()).hexdigest()==review['review_markdown_sha256'],'Stale review text')
        reviews+=1
    return len(lines),reviews


def bank(record,n,forecast=None):
    counts=valid_counts(record['draws']);p=flat(record['probability'])
    require(len(counts)==len(p) and sum(counts)==n,'Lost original starts or changed alphabet')
    require(all(isinstance(x,(int,float)) and math.isfinite(x) and x>=0 for x in p),'Invalid probability')
    require(abs(sum(p)-1)<3e-8,'Incomplete probability law')
    if forecast is not None:
        require(len(p)==len(forecast),'Wrong observer alphabet')
        for x,y in zip(p,forecast):near(x,y,3e-10)
    return counts


def conditional(record,width,n):
    counts=bank(record,n);require(len(counts)==32+2*width,'Wrong source disposition alphabet')
    tail=[counts[32+j]+counts[32+width+j] for j in range(width)];accepted=sum(tail)
    require(accepted>0,'Source admission unresolved');return tail,accepted


def phase(banks,family):
    values=[];size=None
    for axis in ('X','Y'):
        counts=valid_counts(banks[axis]['draws']);n=sum(counts);require(n>0,'Unresolved phase cohort')
        require(n==2**30,'Standing/route-clock original-start denominator changed')
        if 'probability' in banks[axis]:bank(banks[axis],n)
        values.append((counts[0]-counts[1])/n)
        if size is None:size=n
    z=complex(*values);err=math.sqrt(2)*signed_error(size,family)
    require(abs(z)>err,'Unresolved phase');radius=math.asin(err/abs(z));angle=cmath.phase(z)
    return [angle-radius,angle+radius]


def source_law(arm):
    p=[0.]*32;selected=[]
    if arm=='host':p[4+1]=1.;selected=[1.,0.]
    else:
        target=2 if arm=='emitted' else 3
        for sign in (0,1):p[16*sign+4+target]=.25;p[16*sign+4*target+1]=.25
        selected=[.25,.25]
    target={'emitted':2,'host':1,'standard':3}[arm]
    remaining=p[:]
    for sign in (0,1):remaining[16*sign+4+target]=0.
    return p,remaining,selected


def enrolled(probability,arm):
    _,remaining,selected=source_law(arm)
    return remaining+[s*p for s in selected for p in probability]


def graph_edges(record):
    source=(HERE/'dependencies/Lean/Screen/SeamCurrentCarrierQuotient.lean').read_text()
    endpoints=[]
    for name in ('seamLeft','seamRight'):
        match=re.search(r'def '+name+r'\s*:[^!]*!\[([^]]+)\]',source)
        require(match is not None,'Missing OPH incidence')
        endpoints.append([int(x) for x in match.group(1).split(',')])
    mapping=record['native_to_OPH_vertex_map'];require(sorted(mapping)==list(range(12)),'Invalid native/OPH vertex map')
    inverse={v:i for i,v in enumerate(mapping)}
    return sorted(tuple(sorted((inverse[a],inverse[b]))) for a,b in zip(*endpoints))


def configuration_walk(edges,configs,start,ages,retained=True):
    index={c:i for i,c in enumerate(configs)};p=[0.]*len(configs);p[index[start]]=1.;total=[0.]*len(configs)
    for _ in range(ages):
        total=[a+b for a,b in zip(total,p)]
        if retained:
            following=p[:]
            for j,config in enumerate(configs):
                occupied=set(config)
                for a,b in edges:
                    if (a in occupied)!=(b in occupied):
                        destination=tuple(sorted(occupied.symmetric_difference((a,b))));amount=p[j]/(2*len(edges))
                        following[j]-=amount;following[index[destination]]+=amount
            p=following
    return [x/ages for x in total],p


def current_attachment():
    r=read('current_attachment');shots=r['shots_per_bank'];ages=r['marker_ages'];edges=graph_edges(r)
    configs=[tuple(c) for c in r['hole_configurations']]
    require(configs==list(itertools.combinations(range(12),2))+[(v,) for v in range(12)],'Missing actual donor/receiver configurations')
    current_words={arm:configuration_walk(edges,configs,(0,) if arm=='standard' else (0,1),ages) for arm in ('emitted','host','standard')}
    # The unit-excess one-hole marginal follows independently from the full
    # two-hole word, rather than replacing the cooled donor by a fresh stock.
    means={arm:[sum(p for c,p in zip(configs,data[0]) if v in c) for v in range(12)] for arm,data in current_words.items()}
    unit=[a-b for a,b in zip(means['host'],means['standard'])]
    maximum_zero_voltage=maximum_zero_current=0.;count=0;held=[]
    for lab in r['labs']:
        calibration=[bank(b,r['calibration_shots']) for b in lab['clock_calibration']];count+=2
        ci=[interval(b[1],sum(b)) for b in calibration];gain=sub(ci[1],ci[0]);require(gain[0]>0,'Native current clock gain unresolved')
        for a,b in zip(gain,lab['clock_gain_interval_99']):near(a,b)
        native_clock=[lab['clock_calibration'][i]['probability'] for i in (0,1)]
        reads={};flows={};ordinary={}
        for arm in ('emitted','host','standard'):
            source=lab['sources'][arm];p,_,_=source_law(arm)
            sc=bank(source['complete_sign_level_bank'],2**26,p);count+=1
            target={'emitted':2,'host':1,'standard':3}[arm]
            admission=interval(sum(sc[16*s+4+target] for s in (0,1)),2**26)
            for a,b in zip(admission,source['source_admission_interval_99']):near(a,b)
            witness=source['polarization_witness_bank'];wc,wn=conditional(witness,2,shots);count+=1
            wi=interval(wc[1],wn)
            require(wi[1]<.1 if arm=='emitted' else wi[0]>.4,'Actual material witness unresolved')
            for a,b in zip(wi,source['witness_negative_interval_99']):near(a,b)
            panel=lab['panels'][arm];mean,terminal=current_words[arm]
            for a,b in zip(mean,panel['mean_configuration_probability']):near(a,b,3e-10)
            near(sum(len(c)*p for c,p in zip(configs,mean)),1. if arm=='standard' else 2.,3e-10)
            reads[arm]={};ordinary[arm]={};flows[arm]={}
            for v in range(12):
                probability=[mass*point for c,mass in zip(configs,mean) for point in native_clock[0 if v in c else 1]]
                entry=panel['terminal_readings'][str(v)];bank(entry['bank'],shots,enrolled(probability,arm));cc,n=conditional(entry['bank'],3*len(configs),shots);count+=1
                require(n==entry['accepted'],'Wrong conditional current denominator');reads[arm][v]=interval(sum(cc[3*j+1] for j in range(len(configs))),n)
                for a,b in zip(reads[arm][v],entry['clock_dark_interval_99']):near(a,b)
                oc,on=conditional(panel['ordinary_delivered_control'][str(v)],3*len(configs),shots);count+=1
                ordinary[arm][v]=interval(sum(oc[3*j+1] for j in range(len(configs))),on)
            for a,b in edges:
                forward=sum(m/2 for c,m in zip(configs,mean) if b in c and a not in c)
                backward=sum(m/2 for c,m in zip(configs,mean) if a in c and b not in c)
                key=f'{a}/{b}';entry=panel['crossing_readings'][key]
                bank(entry['bank'],shots,enrolled([forward,backward,1-forward-backward],arm));cc,n=conditional(entry['bank'],3,shots);count+=1
                flows[arm][key]=sub(interval(cc[0],n),interval(cc[1],n))
            if arm=='host':require(abs(means[arm][0]+sum(means[arm][1:])-2)<1e-10,'Cooled donor omitted')
        ordinary_voltages={}
        for arm in ('emitted','standard'):
            ordinary_voltages[arm]={}
            for a,b in edges:
                key=f'{a}/{b}';d=sub(sub(reads[arm][a],reads[arm][b]),sub(reads['host'][a],reads['host'][b]))
                corners=[ages*x/(60*g) for x in d for g in gain];voltage=[min(corners),max(corners)]
                forecast=0. if arm=='emitted' else ages*(unit[a]-unit[b])/60
                require(voltage[0]<=forecast<=voltage[1],'Native source/host Green forecast failed')
                for x,y in zip(voltage,lab['source_minus_host_voltage'][arm][key]['interval_99']):near(x,y)
                flow=scale(sub(flows[arm][key],flows['host'][key]),ages/30)
                require(flow[0]<=forecast<=flow[1],'Native source/host directed current failed')
                for x,y in zip(flow,lab['source_minus_host_current'][arm][key]['interval_99']):near(x,y)
                od=sub(sub(ordinary[arm][a],ordinary[arm][b]),sub(ordinary['host'][a],ordinary['host'][b]))
                oc=[ages*x/(60*g) for x in od for g in gain];ordinary_voltages[arm][key]=[min(oc),max(oc)]
                for x,y in zip(ordinary_voltages[arm][key],lab['ordinary_source_minus_host_voltage'][arm][key]):near(x,y)
                if arm=='emitted':maximum_zero_voltage=max(maximum_zero_voltage,*map(abs,voltage));maximum_zero_current=max(maximum_zero_current,*map(abs,flow))
        a,b=lab['held_control_edge'];key=f'{a}/{b}';observed=lab['source_minus_host_voltage']['standard'][key]['interval_99'];parked=ordinary_voltages['standard'][key]
        require(observed[1]<parked[0] or parked[1]<observed[0],'Ordinary-output control failed to discriminate')
        held.append(observed)
    require(count==340,'Missing complete current banks')
    return {'complete_banks':count,'zero_current_interval_absolute_max':maximum_zero_current,'zero_voltage_interval_absolute_max':maximum_zero_voltage,'held_unit_standard_voltage_intervals':held,'actual_donor_retained':True}


def stopped_bank(record,field):
    counts=valid_counts(record[field]);stops=record['terminal_stops']
    require(all(type(s['count']) is int and s['count']>=0 for s in stops),'Invalid refused count')
    require(sum(counts)+sum(s['count'] for s in stops)==record['original_starts'],'Lost original source/preparation/guide starts')
    return counts,sum(counts)


def motion(record):
    counts,n=stopped_bank(record,'launch_terminal_rail_counts');require(n==record['accepted'] and n>0,'Flight admission unresolved')
    value=(counts[0]+counts[3]-counts[1]-counts[2])/n;r=signed_error(n,65536)
    interval_c=[max(-1.,value-r),min(1.,value+r)]
    for a,b in zip(interval_c,record['correlation_interval_99']):near(a,b)
    return interval_c


def velocity(first,second):
    a,b=first;c,d=second;ulo,uhi=1-b,1-a;wlo,whi=1-d,1-c
    denlo,denhi=4*ulo-whi,4*uhi-wlo;require(denlo>0,'Unresolved two-lag denominator')
    result=[1-2*uhi*uhi/denlo,1-2*ulo*ulo/denhi]
    require(0<result[0]<result[1]<1,'Transport inertia unresolved');return result


def spatial(record,n):
    z=[];errors=[]
    for axis in ('X','Y'):
        counts,accepted=stopped_bank(record['banks'][axis],'draws');require(accepted>0,'Spatial preparation unresolved')
        z.append(1-n*counts[1]/accepted);errors.append(n*signed_error(accepted,65536)/2)
    value=complex(*z);error=math.sqrt(sum(x*x for x in errors))
    if record['q_interval_99'] is None:
        require(abs(value)<=error,'Which-position control retained a resolved grating');return None
    require(abs(value)>error,'Spatial phase unresolved');radius=math.asin(error/abs(value));angle=cmath.phase(value);result=[angle-radius,angle+radius]
    for a,b in zip(result,record['q_interval_99']):near(a,b)
    return result


def inertia(q,v):
    lo,hi=q
    if hi<0:lo,hi=-hi,-lo
    require(0<lo<hi<math.pi,'Wrong spatial phase branch')
    sine_low=min(math.sin(lo),math.sin(hi));sine_high=1. if lo<=math.pi/2<=hi else max(math.sin(lo),math.sin(hi))
    return [sine_low*math.sqrt(1/v[1]-1),sine_high*math.sqrt(1/v[0]-1)]


def weak_inertia(expected_stations=None):
    r=read('weak_inertia');ratios=[];finest=[];heavy=[];banks=0;source_join=[]
    stations={'959061','959073'} if expected_stations is None else set(map(str,expected_stations))
    require(set(r['labs'])==stations,'Incomplete independently fixed laboratory census')
    for seed,levels in r['labs'].items():
        require(set(levels)=={'0','1','2'},'Incomplete prior source-setting/board census')
        for level,data in levels.items():
            geometry=r['geometry_and_coherent_preparation'][level];n=len(geometry['A']);require(geometry['A'][0]==1 and geometry['B'][0]==0,'Source/guide receiver or cooled donor changed')
            require(n==8*(2**int(level)),'Changed independently existing owner menu')
            require(set(data['cohorts'])=={'weak','reference'},'Winning source substituted for complete weak/strong census')
            records=data['independent_booking']['swap_records'];signs=[]
            for name in ('aa','bb','ab'):
                row=records[name];require(type(row['yes']) is int and type(row['no']) is int and min(row['yes'],row['no'])>=0,'Invalid source-booking count')
                require(row['yes']+row['no']==2**36,'Source-booking denominator changed')
                signs.append((row['yes']-row['no'])/(2**36))
            booked=math.sqrt(max(0.,min(2.,signs[0]+signs[1]-2*signs[2])))
            near(booked,data['cohorts']['weak']['posted_setting'],3e-10)
            near(math.sqrt(2),data['cohorts']['reference']['posted_setting'])
            clocks={}
            for name,stops in data['actual_shared_route_clocks'].items():
                clocks[name]={}
                for stop,reading in stops.items():
                    p=phase(reading['banks'],65536);elapsed=[-p[1],-p[0]];banks+=2
                    for a,b in zip(elapsed,reading['elapsed_hand_angle_interval_99']):near(a,b)
                    clocks[name][stop]=elapsed
            results={};phases={}
            for name,cohort in data['cohorts'].items():
                source=bank(cohort['source_bank'],2**30,source_law('emitted')[0]);banks+=1
                require(sum(source[16*s+4*a+b] for s in (0,1) for a in range(4) for b in range(4) if a==3 or b==3)==0,'Unobserved opposite-sector source product')
                radius=signed_error(2**30,65536)/2
                require(all(abs(c/(2**30)-p)<=radius for c,p in zip(source,source_law('emitted')[0])),'Complete native source products miss their counted enclosure')
                p=phase(cohort['standing_gap']['banks'],65536);standing=[-p[1],-p[0]];banks+=2;phases[name]=standing
                for a,b in zip(standing,cohort['standing_gap']['standing_gap_interval_99']):near(a,b)
                results[name]={}
                require(set(cohort['panels'])=={'1','-1','2','-2'},'Incomplete signed-winding census')
                for winding,panel in cohort['panels'].items():
                    q=spatial(panel['spatial_phase'],n);v=velocity(motion(panel['first']),motion(panel['second']));t=inertia(q,v);banks+=4
                    for a,b in zip(v,panel['speed_squared_interval_99']):near(a,b)
                    for a,b in zip(t,panel['dimensionless_curvature_inertia_interval_99']):near(a,b)
                    inferred=[math.atan(x) for x in t]
                    require(inferred[0]<=cohort['source_summary']['source_f_minus_e_gap']<=inferred[1],'Transport missed held standing-source phase')
                    require(max(inferred[0],standing[0])<=min(inferred[1],standing[1]),'Independent standing and transport phases disagree')
                    results[name][winding]=t
                source_join.append({'lab':seed,'level':level,'cohort':name,'actual_source_sector_word':'P0 donor / P0 actual collector','actual_collector_A0':1,'cooled_donor_B0':0})
            tw=clocks['weak']['1'];tr=clocks['reference']['1']
            for winding,weak in results['weak'].items():
                reference=results['reference'][winding];ratio=[weak[0]/reference[1]*tw[0]/tr[1],weak[1]/reference[0]*tw[1]/tr[0]]
                for a,b in zip(ratio,data['same_rod_time_inertial_mass_ratio_intervals_99'][winding]):near(a,b)
                require(ratio[1]<.3,'Weak material not lighter than independent reference')
                ratios.append(ratio)
                if n==32:finest.append(ratio)
            for rail,pulse in data['zero_coin_reference_pulses'].items():
                counts,admitted=stopped_bank(pulse,'actual_terminal_A_port_counts');require(admitted>0,'Light-pulse admission unresolved')
                destination=1 if rail=='0' else n-1
                require(counts[destination]==admitted and pulse['terminal_port_ids']==geometry['A'],'Native direction/physical-port rod map failed');banks+=1
            controls=data['controls'];spatial(controls['position_read_spatial_fringe'],n);banks+=2
            for name in ('zero_coin','wire_parked'):
                for stop in ('first','second'):
                    observed=motion(controls[name][stop]);banks+=1
                    if name=='zero_coin':
                        raw=flat(controls[name][stop]['launch_terminal_rail_counts'])
                        require(raw[1]==0 and raw[2]==0 and observed[0]<=1<=observed[1],'Zero-coin actual flight directions changed')
            if 'same_weak_source_eight_native_turns' in controls:
                changed=controls['same_weak_source_eight_native_turns'];p=phase(changed['clock']['banks'],65536);elapsed=[-p[1],-p[0]];banks+=2
                for a,b in zip(elapsed,changed['clock']['elapsed_hand_angle_interval_99']):near(a,b)
                require(max(elapsed[0],8*tr[0])<=min(elapsed[1],8*tr[1]),'Heavy-controller clock lost its same-hand exposure attachment')
                require(set(changed['panels'])=={'1','-1','2','-2'},'Incomplete heavy-control signed-winding census')
                for winding,panel in changed['panels'].items():
                    q=spatial(data['cohorts']['weak']['panels'][winding]['spatial_phase'],n)
                    t=inertia(q,velocity(motion(panel['first']),motion(panel['second'])));banks+=2
                    reference=results['reference'][winding]
                    ratio=[t[0]/reference[1]*elapsed[0]/tr[1],t[1]/reference[0]*elapsed[1]/tr[0]]
                    for a,b in zip(ratio,panel['ratio_to_fixed_reference_interval_99']):near(a,b)
                    require(ratio[0]>1,'Same-source repeated native coin failed heavy ordering');heavy.append(ratio)
    require(len(finest)==8 and len(ratios)==24 and len(heavy)==8,'Missing winding/laboratory comparisons')
    return {'recounted_banks':banks,'all_weak_reference_ratio_upper':max(x[1] for x in ratios),'finest_weak_reference_ratio_upper':max(x[1] for x in finest),'heavy_same_source_ratio_lower':min(x[0] for x in heavy),'native_source_current_joins':len(source_join),'clock_and_rod_factors_retained':True}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--require-full',action='store_true');args=parser.parse_args()
    files,reviews=integrity();result={'files_verified':files,'bound_component_reviews':reviews,'charge':current_attachment(),'lightness':weak_inertia()}
    status=json.loads((HERE/'STATUS.json').read_text());result.update({key:status[key] for key in ('scientific_verdict','filing_verdict','submittable')});print(json.dumps(result,indent=2))
    if args.require_full and not status['submittable']:raise SystemExit(1)


if __name__=='__main__':main()
