"""Fast public count-and-spacing reader, using only the Python standard library."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
TARGETS=(1/4,1/9,1/16)


def certify(base=HERE,parked=False):
    out=json.loads((base/'RESULTS.json').read_text())
    raw=(base/'RECORDS.json.gz').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==out['records_sha256']
    data=json.loads(gzip.decompress(raw))
    n=out['trials']['source_or_phase'];kin=out['trials']['kinetic']
    budget=math.log(2*2**20/.01)
    angle=math.pi/5;gold=(1+math.sqrt(5))/2;norm=1+gold**2
    for cal in data['contact_calibration'].values():
        for armed in cal['cartridges'].values():
            for label,t in [('1',angle/2),('2',angle),('boundary_quarter',angle/4)]:
                a,b,c=armed[label]['Y']
                assert a+b+c==(n if label.startswith('boundary') else kin)
                assert abs((a-b)/(a+b)-math.sin(t))<=math.sqrt(2*budget/(a+b))
                if label in ('1','2'):assert sum(armed[label]['left_words'])==2**26
    for key,source in data['source'].items():
        _,dim,fair=map(int,key.split('/'))
        h=source['hit_probability'];escape=source['escape_probability']
        for lab,row in source['stations'].items():
            assert row['BBminus']==0
            for j,p in enumerate(h):
                def tol(prob):
                    return math.sqrt(2*prob*(1-prob)*budget/n)+2*budget/(3*n)+2e-12
                m=p/2**fair
                for name,prob in [('first_hits',p),('escapes',escape[j]),('AAminus',m*(1-m)),('ABminus',m/2)]:
                    assert abs(row[name][j]/n-prob)<tol(prob)
                for k,v in enumerate(row['surviving_flag_after_each_fair_contact']):
                    before=(row['first_hits'] if k==0 else row['surviving_flag_after_each_fair_contact'][k-1])[j]
                    assert abs(v[j]-before/2)<math.sqrt(before*budget/2)+2e-6
                contrast=math.sqrt(max(0.,(4*row['ABminus'][j]-2*row['AAminus'][j])/n))
                term=(2*norm+2*gold)*contrast**2/16+(norm**2-gold**2)*contrast**4/64
                expected=math.sin(-angle*math.sqrt(term)/2)
                assert abs(2*row['source_half_Yplus'][j]/n-1-expected)<math.sqrt(2*budget/n)
    for row in out['rows'].values():
        for station in row['stations'].values():
            e=station['phase'];delta=station['interval_error'];ranges=station['ranges']['bindings']
            assert e==sorted(e)
            for i,v in enumerate(ranges,1):
                signs=[a/b for a in (e[i]-delta,e[i]+delta) for b in (e[0]-delta,e[0]+delta)]
                assert max(abs(x-y) for x,y in zip((min(signs),max(signs)),v))<2e-8
    for read in data['direct_radial'].values():
        for shot in read['standing_modes']:
            assert sum(shot['fresh_positions'])==out['trials']['fresh_radial']
        history=read['whole_originals_and_each_survivor']
        assert history[0]==2**36 and history[-1]==0
        det=read['local_column'];nlocal=out['trials']['local_period']
        assert sum(det['addresses_after_counted_period'])==det['survivors'][-1]>0
        for k,label in enumerate(('X','Y')):
            a,b,c,reject=det['X_Y_plus_minus_other_abort'][label]
            assert a+b+c+reject==nlocal
            assert abs((a-b)/(a+b+c)-det['amplitude'][k])<math.sqrt(2*budget/(a+b+c))
    for transcript in data['folds'].values():
        for axis,x,sign,a,b,c in transcript:
            assert a!=b and sum(c)==2**22 and all(c[i]==0 for i in (0,3,4,7))
    final=out['rows']['479/1048576/3/2']
    for lab,run in final['stations'].items():
        phases=out['controls']['479']['source_off_first_five'] if parked else run['phase']
        assert all(p<0 for p in phases[:4]),'parked source has no four bound readings'
        assert [d['nodes'] for d in run['radial']]==[0,1,2,3]
        for v,t in zip(run['ranges']['bindings'],TARGETS,strict=True):
            assert v[0]>=.95*t and v[1]<=1.05*t,'binding interval exceeds the registered 5% window'
    return {lab:{'binding_intervals':v['ranges']['bindings'],'transition_13_14':v['ranges']['transitions'],
                 'mean_radii':[d['mean_radius'] for d in v['radial']]}
            for lab,v in final['stations'].items()}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mutate',action='store_true')
    a=p.parse_args()
    try:print(json.dumps(certify(parked=a.mutate),indent=2))
    except AssertionError as e:raise SystemExit('FAIL: '+str(e))
