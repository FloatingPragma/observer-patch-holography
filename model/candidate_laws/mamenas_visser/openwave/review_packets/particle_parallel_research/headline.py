"""Offline observer-record checks for the bound parallel research supplement."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def require(condition,message):
    if not condition:raise ValueError(message)


def read(folder,name='results.json'):
    return json.loads((HERE/'evidence'/folder/name).read_text())


def flatten(value):
    if isinstance(value,list):
        return [item for row in value for item in flatten(row)]
    return [value]


def near(a,b,tolerance=2e-10):
    require(abs(a-b)<=tolerance,f'Numeric record mismatch: {a} vs {b}')


def integrity():
    entries=(HERE/'MANIFEST.sha256').read_text().splitlines()
    for entry in entries:
        expected,name=entry.split('  ',1)
        path=(HERE/name).resolve()
        require(path.is_relative_to(HERE) and path.is_file(),'Invalid manifest path')
        require(hashlib.sha256(path.read_bytes()).hexdigest()==expected,'Manifest mismatch: '+name)
    reviews=0
    for path in (HERE/'evidence').rglob('REVIEW.json'):
        review=json.loads(path.read_text())
        for name,expected in review['source_hashes'].items():
            require(hashlib.sha256((path.parent/name).read_bytes()).hexdigest()==expected,'Stale scientific review: '+name)
        require(hashlib.sha256((path.parent/'REVIEW.md').read_bytes()).hexdigest()==review['review_markdown_sha256'],'Stale review text')
        require(not review.get('submittable',True),'Unexpected filing clearance')
        reviews+=1
    return len(entries),reviews


def particle_hole():
    r=read('row_08/particle_hole')
    require(len(r['reference_rows'])==36 and len(r['source_rows'])==126,'Missing source classes')
    require(len(r['transcript_blocks'])==4536,'Missing transcript blocks')
    expected={'high_high':float(Fraction(1,20736)),'two_excited':float(Fraction(1,5184)),
              'any_positive':float(Fraction(5,5184))}
    for key,value in expected.items():near(r['summary']['all_original_start_departure_probability'][key],value)
    for lab in r['labs']:
        counts=lab['complete_original_start_transcript_counts']
        require(len(counts)==78192 and sum(counts)==lab['original_starts'],'Lost original-start fates')
        totals=dict.fromkeys(expected,0)
        previous=0
        for block in r['transcript_blocks']:
            start,end=block['count_slice'];require(start==previous and end>start,'Incomplete fate partition');previous=end
            if block['response_shape'] is None:continue
            require(block['response_shape']==[2,4,4,2,4,4],'Changed receiving alphabet')
            ref=r['reference_rows'][block['reference_row']]['record']
            source=r['source_rows'][block['source_row']]
            initial=source['input'];out=source['output']
            if initial[0]==ref[0] or initial[2]==ref[2]:continue
            l0,l1=out[1],out[3]
            index=l0*32+l1
            success=counts[start+index]
            if initial[1]==2 and initial[3]==2:totals['high_high']+=success
            if initial[1]>0 and initial[3]>0:totals['two_excited']+=success
            if initial[1]>0 or initial[3]>0:totals['any_positive']+=success
        require(previous==len(counts),'Unaccounted terminal records')
        for key,value in totals.items():
            summary=lab['sufficient_neutral_departure_events'][key]
            require(value==summary['count'],'Departure count mismatch')
            lo,hi=summary['probability_interval_99'];require(lo<=expected[key]<=hi,'Departure outside count enclosure')
    return {'probabilities':expected,'high_pair_counts':[l['sufficient_neutral_departure_events']['high_high']['count'] for l in r['labs']]}


def phase_transport():
    r=read('row_09/phase_transport');lower=[];banks=0
    for lab in r['labs']:
        for bank in lab['complete_AA_AB_receiver_reference_banks'].values():
            require(sum(flatten(bank['draws']))==r['shots_per_bank'],'Lost phase trials');banks+=1
        for sector in (0,1):
            for arm,expected in (('retained',5/8),('dephased',3/8),('ordinary',1/4)):
                correlations={};code=0.
                for axis in ('X','Y','Z'):
                    counts=lab['complete_AA_AB_receiver_reference_banks'][f'{sector}/{arm}/bell/{axis}']['draws']
                    total=[[sum(counts[aa][ab][i][j] for aa in range(2) for ab in range(2)) for j in range(2)] for i in range(3)]
                    correlations[axis]=(total[0][0]-total[0][1]-total[1][0]+total[1][1])/r['shots_per_bank']
                    if axis=='Z':code=sum(total[0]+total[1])/r['shots_per_bank']
                fidelity=(code+correlations['X']-correlations['Y']+correlations['Z'])/4
                summary=lab['summary'][f'{sector}/{arm}'];near(fidelity,summary['bell_fidelity'])
                lo,hi=summary['fidelity_interval_99'];require(lo<expected<hi,'Wrong Bell enclosure')
                if arm=='retained':require(lo>.5,'Separable witness unresolved');lower.append(lo)
    return {'complete_banks':banks,'minimum_entangled_fidelity_lower':min(lower)}


def coulomb_source():
    r=read('row_09/coulomb_source');banks=0
    for lab in r['labs']:
        for sector,row in lab['sectors'].items():
            for label in ('emitted','host','standard','ordinary'):
                for bank in row[label]['banks_by_probe_sector']:
                    require(sum(bank['draws'])==r['shots_per_bank'],'Lost source-assay starts');banks+=1
            for key in ('excess_from_signs_99','excess_from_clock_99'):
                lo,hi=row[key];require(lo<0<hi,'Zero source-load comparison unresolved')
            expected=1-2*int(sector)
            for key in ('standard_from_signs_99','standard_from_clock_99'):
                lo,hi=row[key];require(lo<expected<hi,'Unit sensitivity control failed')
    return {'complete_banks':banks,'excess_source_load':0}


def full_sign_shell():
    r=read('row_09/full_sign_shell');minimum=[];banks=0
    for lab in r['labs']:
        for key,bank in lab['complete_final_binary_banks'].items():
            n,w,arm,stop,axis=key.split('/');n=int(n);w=int(w);stop=int(stop)
            require(sum(bank['draws'])==r['shots_per_bank'],'Lost full-sign trials');banks+=1
            gamma=1/(2*math.sqrt(n));q=2*math.pi*w/(n/2);lam=(1+math.cos(q))/2
            if arm=='native':value=complex(gamma*lam**stop)
            elif arm=='exchange_control':value=complex(gamma*math.cos(stop*q))
            else:
                # The changed comparison also retains an antisymmetric
                # dimer component, so its response is not a scalar power.
                state=[0j]*n;state[0]=state[1]=.25
                for _ in range(stop):
                    for offset in (1,0):
                        for a in range(offset,n,2):
                            b=(a+1)%n;u,v=state[a],state[b]
                            state[a]=(u+v)/2+.25j*(u-v)
                            state[b]=(u+v)/2-.25j*(u-v)
                value=sum(complex(math.cos(-q*(j//2)),math.sin(-q*(j//2)))*x for j,x in enumerate(state))/math.sqrt(n)
            prediction=value.real if axis=='X' else value.imag
            near(bank['probability'][0],(1+prediction)/2)
        for key,summary in lab['summary'].items():
            n,w,arm=key.split('/')
            intervals=[summary['readings'][str(stop)]['X']['interval_99'] for stop in (0,1,2)]
            gap=intervals[0][0]+intervals[2][0]-2*max(abs(x) for x in intervals[1])
            if arm=='native' and int(w):
                require(gap>0,'Real-frequency obstruction unresolved');minimum.append(gap)
            if arm=='exchange_control':
                lo,hi=summary['cosine_polynomial_interval_99'];require(lo<0<hi,'Cosine sensitivity control failed')
    return {'complete_binary_banks':banks,'minimum_recurrence_gap_lower':min(minimum)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--require-full',action='store_true');args=parser.parse_args()
    files,reviews=integrity()
    result={'files_verified':files,'bound_component_reviews':reviews,'particle_hole':particle_hole(),
            'phase_transport':phase_transport(),'coulomb_source':coulomb_source(),'full_sign_shell':full_sign_shell(),
            'OW08_local':'Partial','OW09_local':'Partial','full_credit':'HOLD','submittable':False}
    print(json.dumps(result,indent=2))
    if args.require_full:raise SystemExit(1)


if __name__=='__main__':main()
