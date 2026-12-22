"""Standard-library recount of the frozen clock/envelope observer records."""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent

def require(test,message):
    if not test:raise ValueError(message)

def near(a,b,tol=3e-9):
    require(abs(a-b)<=tol,f'Record mismatch: {a} vs {b}')

def error(n):return math.sqrt(2*math.log(2*8192/.01)/n)+1e-12

def read(name):return json.loads((HERE/'evidence'/name/'results.json').read_text())

def integrity():
    rows=(HERE/'MANIFEST.sha256').read_text().splitlines()
    for row in rows:
        digest,name=row.split('  ',1);p=(HERE/name).resolve()
        require(p.is_relative_to(HERE) and p.is_file(),'Invalid manifest path')
        require(hashlib.sha256(p.read_bytes()).hexdigest()==digest,'Manifest mismatch: '+name)
    reviews=0
    for p in (HERE/'evidence').rglob('REVIEW.json'):
        r=json.loads(p.read_text())
        for name,digest in r['source_hashes'].items():
            require(hashlib.sha256((p.parent/name).read_bytes()).hexdigest()==digest,'Stale component review: '+name)
        require(hashlib.sha256((p.parent/'REVIEW.md').read_bytes()).hexdigest()==r['review_markdown_sha256'],'Stale review text')
        reviews+=1
    return len(rows),reviews

def banks(rows,shots):
    for b in rows.values():
        require(all(isinstance(n,int) and n>=0 for n in b['draws']),'Invalid count')
        require(sum(b['draws'])==shots,'Lost original starts')
        require(abs(sum(b['probability'])-1)<3e-10,'Incomplete instrument law')

def envelope():
    r=read('row_09/envelope_echo');shots=r['shots_per_guide_bank'];radius=error(shots)
    count=moving=failures=0
    def mean(b):return (b['draws'][0]-b['draws'][1])/shots
    for lab in r['labs']:
        for cal in lab['local_calibrations'].values():
            for k in ('determinant_XY','split_XY'):banks(cal[k],r['shots_per_local_calibration'])
        for level in lab['levels'].values():
            idle=level['idle'];banks(idle['banks'],shots)
            for source in level['spatial'].values():banks(source['banks'],shots)
            for label,setting in [('idle','0.0'),('active',str(math.sqrt(2)))]:
                active=level[label];banks(active['banks'],shots)
                calibration=lab['local_calibrations'][setting]
                mu=sum(calibration['mu_interval_99'])/2
                mur=(calibration['mu_interval_99'][1]-calibration['mu_interval_99'][0])/2
                for w,archived in level['comparisons'][label].items():
                    points=[];errors=[]
                    for t in (0,1,2):
                        gain=mean(idle['banks'][f'0/{t}/0/X']);low=gain-radius
                        require(low>0,'Unresolved common gain')
                        raw=sum(complex(mean(active['banks'][f'{d}/{t}/{w}/X']),mean(active['banks'][f'{d}/{t}/{w}/Y'])) for d in (0,1))/2
                        z=raw/gain;point=(cmath.exp(1j*mu*t)*z).real
                        bound=math.sqrt(2)*radius/low+abs(raw)*radius/(low*gain)+abs(z)*t*mur
                        near(point,archived['returns'][str(t)]['centered_cosine'])
                        points.append(point);errors.append(bound)
                    require(abs(points[0]-1)<=errors[0],'Launch coherence absent')
                    a=calibration['rest_half_split_interval_99'];q=level['spatial'][w]['phase_interval_99']
                    def cosbox(v):
                        values=[math.cos(x) for x in v]
                        return [min(values),1. if v[0]<=0<=v[1] else max(values)]
                    expected=[x*y for x in cosbox(a) for y in cosbox(q)]
                    require(points[1]+errors[1]>=min(expected) and max(expected)>=points[1]-errors[1],'Finite shell forecast failed')
                    residual=points[2]-2*points[1]**2+1
                    allowed=errors[2]+4*abs(points[1])*errors[1]+2*errors[1]**2
                    require(abs(residual)<=allowed,'Second-time recurrence failed')
                    uncentered=archived['returns']['1']['normalized_complex_return'][0]
                    hit=not(uncentered+errors[1]<min(expected) or max(expected)<uncentered-errors[1])
                    require(hit==archived['uncentered_hits_centered_forecast'],'Incorrect raw-branch comparison')
                    count+=1;moving+=w!='0';failures+=label=='active' and not hit
        for control in lab['controls'].values():banks(control['banks'],shots)
    require((count,moving,failures)==(48,36,22),'Missing shell comparisons')
    return {'finite_comparisons':count,'held_moving_comparisons':moving,'uncentered_active_failures':failures}

def guide():
    r=read('row_09/guide_energy');shots=r['shots_per_bank'];nbanks=0
    for lab in r['labs']:
        for panel in lab['panels']:
            banks(panel['banks'],shots)
            constants=[]
            for key,bank in panel['banks'].items():
                stop,reader=key.split('/')
                values=[panel['internal_gap'],2*panel['internal_gap']] if reader=='internal' else panel['complete_generator_labels']
                width=len(values)+3;counts=[sum(bank['draws'][path*width+j] for path in range(4)) for j in range(len(values))]
                admitted=sum(counts);point=sum(n*v for n,v in zip(counts,values))/admitted
                bound=(max(values)-min(values))*error(admitted)/2
                summary=panel['summary'][key]
                require(admitted==summary['moving_admissions'] and shots==summary['original_starts'],'Conditional denominator mismatch')
                near(point,summary['mean'],3e-8)
                require(point-bound<=summary['computed_conditional_mean']<=point+bound,'Spectral mean outside enclosure')
                if reader=='complete_generator':constants.append(summary['computed_conditional_mean'])
                nbanks+=1
            require(max(constants)-min(constants)<2e-10,'Complete generator mean changed')
            require(panel['summary']['1/internal']['computed_conditional_mean']>panel['summary']['0/internal']['computed_conditional_mean']+.4,'Internal-drift sensitivity absent')
    return {'original_start_banks':nbanks,'complete_generator_conserved':True,'internal_dial_changes':True}

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--require-full',action='store_true');args=parser.parse_args()
    files,reviews=integrity();result={'files_verified':files,'bound_component_reviews':reviews,'envelope':envelope(),'guide_generator':guide()}
    status=json.loads((HERE/'STATUS.json').read_text());result.update({k:status[k] for k in ('full_credit_verdict','submittable','full_row_G6_clearance')})
    print(json.dumps(result,indent=2))
    if args.require_full and not status['submittable']:raise SystemExit(1)

if __name__=='__main__':main()
