"""Offline, standard-library recount of the frozen source-clock records."""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def near(a, b, tolerance=3e-9):
    require(abs(a-b) <= tolerance, f"Record mismatch: {a} versus {b}")


def flatten(values):
    if isinstance(values, list):
        return [x for value in values for x in flatten(value)]
    return [values]


def signed_error(shots, family):
    return math.sqrt(2*math.log(2*family/.01)/shots)+1e-12


def phase(banks, family):
    def mean(bank):
        n=sum(bank['draws'])
        return (bank['draws'][0]-bank['draws'][1])/n
    z=complex(mean(banks['X']), mean(banks['Y']))
    radius=math.sqrt(2)*signed_error(sum(banks['X']['draws']), family)
    require(abs(z)>radius, 'Unresolved quadrature phase')
    error=math.asin(radius/abs(z)); point=cmath.phase(z)
    return [point-error, point+error]


def read(component):
    return json.loads((HERE/'evidence'/component/'results.json').read_text())


def check_banks(obj, expected):
    if isinstance(obj, dict):
        if 'draws' in obj and 'probability' in obj:
            counts=flatten(obj['draws']); probabilities=flatten(obj['probability'])
            require(all(type(n) is int and n >= 0 for n in counts), 'Invalid count')
            require(all(isinstance(p,(int,float)) and math.isfinite(p) and p >= 0 for p in probabilities), 'Invalid probability')
            require(sum(counts)==expected, 'Lost original starts')
            require(len(counts)==len(probabilities), 'Changed outcome alphabet')
            require(abs(sum(probabilities)-1)<3e-8, 'Incomplete probability law')
            return 1
        return sum(check_banks(value, expected) for value in obj.values())
    if isinstance(obj,list):
        return sum(check_banks(value, expected) for value in obj)
    return 0


def integrity():
    rows=(HERE/'MANIFEST.sha256').read_text().splitlines()
    for row in rows:
        digest, name=row.split('  ',1); path=(HERE/name).resolve()
        require(path.is_relative_to(HERE) and path.is_file(), 'Invalid manifest path')
        require(hashlib.sha256(path.read_bytes()).hexdigest()==digest, 'Manifest mismatch: '+name)
    reviews=0
    for path in (HERE/'evidence').rglob('REVIEW.json'):
        review=json.loads(path.read_text())
        for name,digest in review['source_hashes'].items():
            require(hashlib.sha256((path.parent/name).read_bytes()).hexdigest()==digest, 'Stale component review: '+name)
        for name,digest in review.get('dependency_hashes',{}).items():
            require(hashlib.sha256((HERE/'dependencies'/name).read_bytes()).hexdigest()==digest, 'Stale dependency review: '+name)
        require(hashlib.sha256((path.parent/'REVIEW.md').read_bytes()).hexdigest()==review['review_markdown_sha256'], 'Stale review text')
        reviews+=1
    mapping=json.loads((HERE/'SOURCE_MAP.json').read_text())
    for name,digest in mapping['dependency_hashes'].items():
        require(hashlib.sha256((HERE/'dependencies'/name).read_bytes()).hexdigest()==digest,'Dependency custody mismatch: '+name)
    return len(rows), reviews


def source_clock():
    record=read('row_08/observer_time'); shots=record['shots_per_bank']
    inputs=record['native_source_inputs']; theta=inputs['theta']; s=record['posted_contrast']
    gaps=[]
    for left,right in inputs['edge_vectors_by_triplet']:
        cross=[left[1]*right[2]-left[2]*right[1], left[2]*right[0]-left[0]*right[2], left[0]*right[1]-left[1]*right[0]]
        axis=[s*(left[j]+right[j])/4+s*s*cross[j]/8 for j in range(3)]
        gaps.append(theta*math.sqrt(sum(x*x for x in axis)))
    rays=[[complex(i==j) for j in range(3)] for i in range(3)]
    rays += [[(rays[i][k]+factor*rays[j][k])/math.sqrt(2) for k in range(3)] for i,j in ((0,1),(0,2),(1,2)) for factor in (1,1j)]
    banks=0; maximum=0; measured_rates={}
    for lab in record['labs']:
        banks+=check_banks(lab['independent_clock_cohorts'],shots)
        banks+=check_banks(lab['source_ramsey_cohorts'],shots)
        banks+=check_banks(lab['complete_M3_process_banks'],shots)
        for key,bank in lab['complete_M3_process_banks'].items():
            sector,time,prep,analyzer=key.split('/'); gamma=gaps[int(sector)]
            v=rays[int(prep)]; w=rays[int(analyzer)]; t=float(time)
            probability=abs(sum(w[k].conjugate()*cmath.exp(-1j*k*gamma*t)*v[k] for k in range(3)))**2
            maximum=max(maximum,abs(probability-bank['probability'][0]))
            near(probability,bank['probability'][0],2e-10)
            near(1-probability,bank['probability'][1],2e-10)
            near(0,bank['probability'][2],2e-10)
            require(all(abs(n/shots-p)<=signed_error(shots,32768)/2 for n,p in zip(bank['draws'],(probability,1-probability,0))), 'Process forecast failed')
        phases={}
        for role in ('independent_clock_cohorts','source_ramsey_cohorts'):
            phases[role]={}
            for sector,times in lab[role].items():
                phases[role][sector]={}
                for time,cohort in times.items():
                    interval=phase(cohort['banks'],32768); positive=[-interval[1],-interval[0]]
                    for a,b in zip(positive,cohort['positive_phase_interval_99']):near(a,b)
                    require(positive[0]<=gaps[int(sector)]*float(time)<=positive[1], 'Native gap outside phase interval')
                    phases[role][sector][time]=positive
        measured_rates[str(lab['seed'])]={}
        for sector in ('0','1'):
            enclosures=[]
            for time in record['exposures'][1:]:
                numerator=phases['source_ramsey_cohorts'][sector][str(time)]
                denominator=phases['independent_clock_cohorts']['1'][str(time)]
                ratio=[numerator[0]/denominator[1],numerator[1]/denominator[0]]
                enclosures.append(ratio)
                require(ratio[0]<=gaps[int(sector)]/gaps[1]<=ratio[1], 'Common hand ratio failed')
                for a,b in zip(ratio,lab['common_clock_gap_rates'][f'{sector}/{time}']['gap_per_common_clock_radian_interval_99']):near(a,b)
            measured_rates[str(lab['seed'])][sector]=[max(x[0] for x in enclosures),min(x[1] for x in enclosures)]
    return {'original_start_banks':banks, 'coordinate_derived_native_gaps':gaps, 'process_probability_residual_max':maximum, 'computed_common_clock_rates':[gaps[0]/gaps[1],1.], 'record_rate_intersections_99':measured_rates}


def source_branch():
    record=read('row_09/positive_branch'); shots=record['shots_per_guide_bank']; source_shots=record['shots_per_source_bank']
    banks=0; intervals=[]
    for lab in record['labs']:
        banks+=check_banks(lab['axial_blank_trace_calibration'],source_shots)
        axial=phase(lab['axial_blank_trace_calibration']['banks'],8192); axial=[-axial[1]/2,-axial[0]/2]
        for a,b in zip(axial,lab['axial_blank_trace_calibration']['mu_interval_99']):near(a,b)
        for source in lab['sources'].values():
            bank=source['source_sign_level_bank']; banks+=check_banks(bank,source_shots)
            host=source['host_level']; donor=source['donor_level']
            admitted=sum(bank['draws'][sign][host][donor] for sign in (0,1))
            require(abs(admitted/source_shots-.5)<=signed_error(source_shots,8192)/2, 'Native emission rate failed')
        for key,panel in lab['panels'].items():
            banks+=check_banks(panel['idle'],shots)+check_banks(panel['active'],shots)
            def mean(bank):return (bank['draws'][0]-bank['draws'][1])/shots
            idle=panel['idle']; active=panel['active']; gain=mean(idle['1/X']); radius=signed_error(shots,8192)
            lower=gain-radius; require(lower>0,'Unresolved source-matched gain')
            z=complex(mean(active['1/X']),mean(active['1/Y']))/gain
            error=math.sqrt(2)*radius/lower+abs(z)*radius/lower
            angle_error=math.asin(error/abs(z)); raw=[-cmath.phase(z)-angle_error,-cmath.phase(z)+angle_error]
            mu=axial if key.startswith('f_over_e/') else lab['independent_ground_blank_mu_interval_99']
            centered=[raw[0]-mu[1],raw[1]-mu[0]]
            for a,b in zip(raw,panel['reading']['one_period_raw_frequency_interval_99']):near(a,b)
            for a,b in zip(centered,panel['reading']['centered_frequency_interval_99']):near(a,b)
            require(centered[1]<0 if key.startswith('e_over_g/') else centered[0]>0, 'Wrong signed source branch')
            z2=complex(mean(active['2/X']),mean(active['2/Y']))/mean(idle['2/X'])
            error2=math.sqrt(2)*radius/(mean(idle['2/X'])-radius)+abs(z2)*radius/(mean(idle['2/X'])-radius)
            require(abs(z2-z*z)<=error2+2*abs(z)*error+error*error,'Second-time source character failed')
            if key.startswith('f_over_e/'):intervals.append(centered)
    return {'original_start_banks':banks,'actual_axial_upper_positive_frequency_union':[min(x[0] for x in intervals),max(x[1] for x in intervals)],'phase_absolute_value_used':False}


def recipient_context():
    record=read('row_08/recipient_chronometry'); shots=2**24; count=0; gaps=[]
    for lab in record['labs']:
        count+=check_banks(lab['complete_banks'],shots)
        for index in (0,1):
            for sector in (0,1):
                readings=[]
                for order in ('source_first','recipient_last'):
                    bank=lab['complete_banks'][f'{index}/{sector}/0/{order}/e/source/1']
                    counts=bank['draws'][1][0][0]; admitted=sum(counts)
                    probability=counts[0]/admitted; radius=signed_error(admitted,16384)/2
                    interval=[max(0.,probability-radius),min(1.,probability+radius)]
                    archived=lab['readings'][f'{index}_{sector}'][order]
                    require(admitted==archived['accepted'],'Recipient context denominator changed')
                    for a,b in zip(interval,archived['ground_probability_interval_99']):near(a,b)
                    readings.append(interval)
                gap=readings[1][0]-readings[0][1]; require(gap>0,'Clock-context mismatch unresolved');gaps.append(gap)
    return {'original_start_banks':count,'measured_clock_order_gap_lower_min':min(gaps),'same_spectrum_implies_same_flow':False}


def matched_wire():
    path=HERE/'evidence/row_08/matched_clock_wire/results.json'
    if not path.exists():return {'included':False}
    record=json.loads(path.read_text()); banks=0; complete=0
    for lab in record['labs'].values():
        for board,bank in lab['all_start_collection'].items():
            require(all(type(n) is int and n>=0 for n in bank['draws']),'Invalid wire count')
            require(sum(bank['draws'])==bank['original_starts'],'Wire lost original starts')
            fates=record['terminal_fates'][board]
            require(all(isinstance(f['probability'],(int,float)) and math.isfinite(f['probability']) and f['probability']>=0 for f in fates),'Invalid wire probability')
            require(len(fates)==len(bank['draws']),'Wire fate alphabet changed')
            selected=[(f,n) for f,n in zip(fates,bank['draws']) if f.get('complete') and record['source_fates'][f['source_fate']]['charged_pair_input']]
            require(sum(n for f,n in selected)==bank['qualified_count'], 'Wire qualified denominator changed')
            incoming=sum(n*record['source_fates'][f['source_fate']]['source_clock_excess'] for f,n in selected)
            outgoing=sum(n*f['receiver_excess'] for f,n in selected)
            near(incoming,bank['qualified_source_excess_sum'],2e-6)
            near(outgoing,bank['qualified_remote_excess_sum'],2e-6)
            near(incoming,outgoing,2e-6)
            banks+=1;complete+=bank['qualified_count']
        for key,panel in lab['same_source_phase'].items():
            for bank in panel['complete_banks'].values():
                require(all(type(n) is int and n>=0 for n in bank['draws']),'Invalid wire count')
                require(all(isinstance(row['probability'],(int,float)) and math.isfinite(row['probability']) and row['probability']>=0 for row in bank['rows']),'Invalid wire probability')
                require(sum(bank['draws'])==bank['original_starts'],'Wire phase lost original starts')
                require(len(bank['rows'])==len(bank['draws']),'Wire phase alphabet changed')
                require(abs(sum(row['probability'] for row in bank['rows'])-1)<3e-8,'Wire phase incomplete law')
                banks+=1
            for sign in (0,1):
                conditioned={}
                for axis,bank in panel['complete_banks'].items():
                    counts=[0,0,0]
                    for row,n in zip(bank['rows'],bank['draws']):
                        if row['fate']=='complete' and row['source_sign']==sign:
                            counts[row['receiver_outcome']]+=n
                    conditioned[axis]={'draws':counts}
                if 'readings' in panel:
                    observed=phase(conditioned,4096); archived=panel['readings'][sign]
                    require([sum(bank['draws']) for bank in conditioned.values()]==archived['accepted_counts'],'Wire phase cohort denominator changed')
                    for a,b in zip(observed,archived['phase_interval_99']):near(a,b)
                    if key.endswith('/native') and sign==1:
                        require(observed[1]<0,'Native signed source phase absent')
                    else:
                        require(observed[0]<=0<=observed[1],'Disabled or plus-source control moved')
                elif key.endswith('/no_wire'):
                    require(all(sum(bank['draws'])==0 for bank in conditioned.values()),'No-wire arm exported a receiver')
                elif key.endswith('/path_read'):
                    for bank in conditioned.values():
                        n=sum(bank['draws']);require(n>0,'Path-read arm lost all specimens')
                        require(abs(bank['draws'][0]-bank['draws'][1])/n<=signed_error(n,4096),'Path-read control retained resolved coherence')
    return {'included':True,'original_start_banks':banks,'qualified_charged_collection_draws':complete,'matched_endpoint_operator_residual':record['operator_audit']['actual_matched_native_clock_operator_residual']}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--require-full',action='store_true');args=parser.parse_args()
    files,reviews=integrity(); result={'files_verified':files,'bound_component_reviews':reviews,'source_clock':source_clock(),'actual_source_branch':source_branch(),'recipient_context':recipient_context(),'matched_wire':matched_wire()}
    status=json.loads((HERE/'STATUS.json').read_text());result.update({key:status[key] for key in ('full_credit_verdict','submittable','full_row_G6_clearance')})
    print(json.dumps(result,indent=2))
    if args.require_full and not status['submittable']:raise SystemExit(1)


if __name__=='__main__':main()
