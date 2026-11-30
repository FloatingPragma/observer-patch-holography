import json,hashlib
from pathlib import Path
import numpy as np
from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation,wide_draws
import argparse
parser=argparse.ArgumentParser(description='Read-only center replay; run from the RER root.')
parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'archive_data')
args=parser.parse_args()
D=args.data
c=json.loads((D/'complete.json').read_text());r=json.loads((D/'center.records.json').read_text());k=json.loads((D/'center.clock.json').read_text())
manifest=dict((name,h) for h,name in (line.split('  ',1) for line in (D/'archive.sha256').read_text().splitlines()))
assert all(hashlib.sha256((D/n).read_bytes()).hexdigest()==manifest[n] for n in ['center.records.json','center.clock.json'])
assert len(r['owners'])==1
owner=r['owners'][0];history=owner['history']
assert len(history)==1000 and [v['sweep'] for v in history]==list(range(1,1001))
assert owner['owner']==k['owner']==c['center'] and owner['sector_word']==k['sector_word']
assert r['run']['topology_digest']==k['topology_digest']==c['topology_digest']
assert r['run']['records_sha256']==k['source_array_hashes']==c['records_sha256']
assert all(g['center_port']!=0 for g in k['gateways'])
visits=0.;counts=[0]*5;triplet=(owner['sector_word']>>0)&1;ray=np.array([1.,0.,0.]);draw=wide_draws(202)
bit_errors=0
for i,row in enumerate(history):
 assert len(row['sign_banks'])==33 and all(0<=v<256 for v in row['sign_banks'])
 assert all(0<=row[v]<4096 for v in ['click_word_A','click_word_B'])
 assert row['coincident_ports']==[b for b in range(12) if (row['click_word_A']&row['click_word_B'])>>b&1]
 order=range(30) if i%2==0 else range(29,-1,-1)
 for seam in order:
  p,q=mv.LABELLING[seam]
  if 0 not in (p,q):continue
  n=min(row['sign_banks'][seam].bit_count(),4);counts[n]+=1
  visits+=float(np.sqrt((n/2)*(4+n/2)/12))
  turn=rotation(p,q,n)[3*triplet:3*triplet+3,3*triplet:3*triplet+3].real
  ray=turn@ray
 probability=np.clip(1-ray[0]**2,0,1)
 uniforms=draw(i,2,0,(int(owner['owner']),),24).reshape(2,12)
 expected=(uniforms[:,0]<probability).astype(int)
 actual=np.array([row['click_word_A']&1,row['click_word_B']&1])
 bit_errors+=int(np.count_nonzero(expected!=actual))
 assert abs(visits-k['clock_port_reference_visits_by_sweep'][i])<6e-9
assert bit_errors==0 and counts==k['clock_count_distribution']
p=Path('model/candidate_laws/mamenas_visser/openwave/row_11/long_slice/wide_trajectory.npz')
with np.load(p,allow_pickle=False) as z:
 row=list(map(int,z['owners'])).index(int(owner['owner']))
 assert int(z['words'][row])==owner['sector_word']
 np.testing.assert_array_equal(z['sign_banks'][:,row],np.array([v['sign_banks'] for v in history[:48]]))
 np.testing.assert_array_equal(z['click_words'][:,row],np.array([[v['click_word_A'],v['click_word_B']] for v in history[:48]]))
result={'scope':'Fresh bounded check of downloaded center files; not a full 370GB replay or independent source implementation.','archived_sha256_matches':['center.records.json','center.clock.json'],'center_sweeps':len(history),'all_record_bit_ranges_and_coincidence_sets_valid':True,'first_48_sweeps_equal_local_wide_reference':True,'port0_replayed_detector_bits':2000,'port0_detector_mismatches':bit_errors,'port0_reference_visits':visits,'port0_count_distribution':counts,'dependencies':['numpy','current candidate.py (unchanged from OW08 source90ac)','formation dynamic_slice.rotation and wide_draws'],'reading_scope':'theorem-decoded native internal reference visits, not an independent new spin-analyzer acquisition, continuous-time full-M3 calibration, or same-product energy export','source_digests':{str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in [Path(mv.__file__),Path('model/experiments/mamenas_visser_formation/dynamic_slice.py'),p]},'downloaded_digests':{n:hashlib.sha256((D/n).read_bytes()).hexdigest() for n in ['complete.json','center.records.json','center.clock.json','archive.sha256','mv-catalog.json']}}
print(json.dumps(result,indent=2))
