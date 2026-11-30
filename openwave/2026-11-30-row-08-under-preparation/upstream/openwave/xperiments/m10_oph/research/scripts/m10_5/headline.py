"""Offline observer-record check of the complete OW-08 primary evidence."""
import argparse
import cmath
import json
import importlib.util
import math
from itertools import product
from decimal import Decimal
from pathlib import Path

HERE=Path(__file__).resolve().parent


def local_reader(name):
    spec=importlib.util.spec_from_file_location(name,HERE/(name+'.py'))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


reader=local_reader('reader_lib')
for name in ('integrity','source_clock','recipient_context','matched_wire','read','require','near','check_banks','phase','signed_error'):
    globals()[name]=getattr(reader,name)
charge_reader=local_reader('charge_reader')
particle_hole=charge_reader.particle_hole


def acceptance_control():
    record=read('row_08/acceptance_controls');source=read('row_08/observer_time')
    theta=source['native_source_inputs']['theta'];s=source['posted_contrast'];gaps=[]
    for a,b in source['native_source_inputs']['edge_vectors_by_triplet']:
        cross=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
        vector=[s*(a[j]+b[j])/4+s*s*cross[j]/8 for j in range(3)]
        gaps.append(theta*math.sqrt(sum(x*x for x in vector)))
    rays=[[complex(i==j) for j in range(3)] for i in range(3)]
    rays += [[(rays[i][k]+f*rays[j][k])/math.sqrt(2) for k in range(3)] for i,j in ((0,1),(0,2),(1,2)) for f in (1,1j)]
    count=0;result={};probability=(1-2**-20)**12/324
    require(record['exposures']==[.25,1.,2.] and record['shots_per_bank']==2**24 and record['collection_starts']==2**26,'Changed declared control inputs')
    require(set(record['models'])=={'native','zero_generator'},'Missing declared changed-law model')
    process_keys={f'{b}/{t}/{i}/{j}' for b in (0,1) for t in (.25,1.,2.) for i in range(9) for j in range(9)}
    phase_keys={f'{b}/{t}' for b in (0,1) for t in (.25,1.,2.)}
    for name,model in record['models'].items():
        require(model['theta']==(theta if name=='native' else 0.),'Changed declared native/null law')
        require({lab['seed'] for lab in model['labs']}=={927101,927109} and len(model['labs'])==2,'Missing declared station')
        ratio=model['theta']/theta;actual=model['actual_host_relative_generator_gaps']
        for b in (0,1):
            for level in range(3):near(actual[b][level],ratio*gaps[b]*level,3e-10)
        expected_primary=max(max(x) for x in actual)>1e-12
        require(expected_primary==model['positive_energy_primary'],'Primary gate uses wrong law energy')
        source_rows=model['source_rows'];require(len(source_rows)==126,'Missing source outcomes')
        expected_sources={}
        for a,l,b,j in product(range(2),range(3),range(2),range(3)):
            if (a,l)==(b,j):expected_sources[((a,l,b,j),0,(a,l,b,j))]=1/36
            else:
                for sign in (0,1):
                    for out in ((a,l,b,j),(b,j,a,l)):expected_sources[((a,l,b,j),sign,out)]=1/144
        actual_sources={(tuple(r['input']),r['sign'],tuple(r['output'])):r['probability'] for r in source_rows}
        require(len(actual_sources)==126 and actual_sources.keys()==expected_sources.keys(),'Missing or duplicated enrolled source class')
        for row in source_rows:
            a,l,b,j=row['input'];c,n,d,k=row['output']
            same=(a,l)==(b,j)
            require(row['sign'] in (0,1),'Bad source sign')
            require([c,n,d,k] in ([a,l,b,j],[b,j,a,l]),'Invented source mode')
            near(row['probability'],1/36 if same else 1/144)
            if same:require(row['sign']==0,'Identical inputs acquired a minus sign')
        fates=model['collection_fates'];require(len(fates)==4920,'Incomplete collection fates')
        qualified=[];weights=[];complete_prob=0.
        expected_fates=set()
        for ref in product(range(2),range(3),range(2),range(3)):
            for i,src in enumerate(source_rows):
                b,l,c,j=src['output'];dispatch=ref[1]==ref[3]==0 and ref[0]!=ref[2] and (b,c)==(ref[0],ref[2]) and int(l>0)+int(j>0)==1
                expected_fates.update((ref,i,k) for k in (range(13) if dispatch else (None,)))
        actual_fates={(tuple(r['reference']),r['source_row'],r['wire_terminal']) for r in fates}
        require(len(actual_fates)==4920 and actual_fates==expected_fates,'Missing or duplicated reference/collection fate')
        for row in fates:
            ref=row['reference'];src=source_rows[row['source_row']];b,l,c,j=src['output']
            eligible=ref[1]==ref[3]==0 and ref[0]!=ref[2]
            restored=eligible and (b,c)==(ref[0],ref[2]);hot=int(l>0)+int(j>0)
            charged=eligible and (src['input'][0],src['input'][2])==(1-ref[0],1-ref[2])
            dispatch=restored and hot==1;terminal=row['wire_terminal']
            p=src['probability']/36
            if dispatch:
                require(type(terminal) is int and 0<=terminal<=12,'Lost wire outcomes')
                p*= (1-2**-20)**terminal*(2**-20 if terminal<12 else 1.)
            else:require(terminal is None,'Dispatch installed on wrong class')
            near(p,row['probability'])
            q=dispatch and charged and terminal==12
            require(row['complete']==(dispatch and terminal==12),'Invalid complete flag')
            energy=actual[b][l]+actual[c][j]
            if restored:near(row['source_pair_excess'],energy)
            if row['complete']:near(row['receiver_excess'],energy)
            qualified.append(q);weights.append(int(Decimal(str(actual[b][l]))*10**12)+int(Decimal(str(actual[c][j]))*10**12))
            if q:complete_prob+=p
        near(complete_prob,probability,3e-10)
        for lab in model['labs']:
            require(set(lab['complete_process_banks'])==process_keys,'Missing declared full-M3 process bank')
            require(set(lab['source_phase_banks'])==phase_keys,'Missing declared source phase panel')
            count+=check_banks(lab['complete_process_banks'],record['shots_per_bank'])
            for key,bank in lab['complete_process_banks'].items():
                b,t,i,j=key.split('/');v=rays[int(i)];w=rays[int(j)]
                value=abs(sum(w[k].conjugate()*v[k]*cmath.exp(-1j*ratio*gaps[int(b)]*k*float(t)) for k in range(3)))**2
                for p,e in zip(bank['probability'],(value,1-value,0.),strict=True):near(p,e)
                n=sum(bank['draws']);bound=signed_error(n,32768)/2
                require(all(abs(c/n-p)<=bound for c,p in zip(bank['draws'],(value,1-value,0.),strict=True)),'Process detector misses law')
                require(bank['draws'][2]==0,'Wrong-sector leak')
            for key,panel in lab['source_phase_banks'].items():
                require(set(panel['banks'])=={'X','Y'},'Missing source quadrature')
                b,t=key.split('/');z=cmath.exp(-1j*ratio*gaps[int(b)]*float(t))
                for axis,value in (('X',z.real),('Y',z.imag)):
                    bank=panel['banks'][axis];prediction=((1+value)/2,(1-value)/2,0.)
                    for observed,expected in zip(bank['probability'],prediction,strict=True):near(observed,expected)
                    n=sum(bank['draws']);bound=signed_error(n,32768)/2
                    require(all(abs(c/n-v)<=bound for c,v in zip(bank['draws'],prediction,strict=True)),'Source phase frequencies miss native law')
                    require(bank['draws'][2]==0,'Source phase wrong-sector leak')
                count+=check_banks(panel['banks'],record['shots_per_bank']);interval=phase(panel['banks'],32768)
                for a,b in zip(interval,panel['phase_interval_99'],strict=True):near(a,b)
                require(interval[1]<0 if expected_primary else interval[0]<=0<=interval[1],'Native/null phase distinction fails')
            bank=lab['collection'];draws=bank['draws'];n=bank['original_starts']
            require(n==record['collection_starts'] and len(draws)==len(fates),'Collection denominator changed')
            require(all(type(x) is int and x>=0 for x in draws) and sum(draws)==n,'Invalid collection counts')
            number=sum(x for x,q in zip(draws,qualified,strict=True) if q)
            require(number==bank['qualified_count'],'Wrong source cohort')
            energy=sum(x*w for x,w,q in zip(draws,weights,qualified,strict=True) if q)
            require(energy==bank['qualified_source_energy_sum_integer_1e12_units']==bank['qualified_receiver_energy_sum_integer_1e12_units'],'Changed same-event energy ledger')
            require(energy>0 if expected_primary else energy==0,'Null law inherited native energy')
            count+=1
        result[name]={'charged_material_collection_probability':complete_prob,'positive_source_generator_energy':expected_primary}
    return {'banks':count,'models':result}


def main():
    global HERE
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--packet',type=Path,required=True)
    args=parser.parse_args()
    HERE=args.packet.resolve()
    binding=Path(__file__).resolve().parents[2]/'data/m10_5_packet.json'
    expected=json.loads(binding.read_text())['evidence_manifest_sha256']
    import hashlib
    require(hashlib.sha256((HERE/'EVIDENCE.sha256').read_bytes()).hexdigest()==expected,'Different scientific evidence manifest')
    for line in (HERE/'EVIDENCE.sha256').read_text().splitlines():
        digest,name=line.split('  ',1);path=(HERE/name).resolve()
        require(path.is_relative_to(HERE) and path.is_file(),'Invalid evidence path')
        require(hashlib.sha256(path.read_bytes()).hexdigest()==digest,'Scientific evidence changed: '+name)
    reader.HERE=HERE
    charge_reader.HERE=HERE
    files,reviews=integrity()
    result={'files_verified':files,'component_reviews':reviews,'charge_departure':particle_hole(),'source_time':source_clock(),
            'recipient_context':recipient_context(),'same_pair_export':matched_wire(),'primary_changed_law':acceptance_control()}
    require(result['source_time']['original_start_banks']==2380,'Source time census incomplete')
    require(result['recipient_context']['original_start_banks']==960,'Recipient context census incomplete')
    require(result['same_pair_export']['original_start_banks']==38,'Source/export census incomplete')
    require(result['primary_changed_law']['banks']==1996,'Changed-law census incomplete')
    result['scope']='Finite primary record comparisons passed; no platform award or release eligibility is inferred.'
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
