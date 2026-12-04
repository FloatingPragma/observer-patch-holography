from pathlib import Path
from collections import defaultdict
import hashlib
import json
import sys

import numpy as np
P=Path(sys.argv[1])/'level202-r3000'
PINS=json.loads((P/'manifest.json').read_text())['files']
M=json.loads((P/'face-field'/'manifest.json').read_text())
for relative in ('material/electric-summary.json','material/summary.json','material/geometry.json','face-field/manifest.json','face-field/ticks.ndjson','face-field/offsets.u64'):
 with (P/relative).open('rb') as f:
  assert hashlib.file_digest(f,'sha256').hexdigest()==PINS[str(Path(P.name)/relative)]['sha256']
G=json.loads((P/'material/geometry.json').read_text())
N=G['owners']
keys=np.memmap(P/'material/keys.u64',mode='r',dtype='<u8',shape=N)
edges=np.memmap(P/'material/neighbors.u32',mode='r',dtype='<u4',shape=(N,3))
electric=np.memmap(P/'material/electric.i8',mode='r',dtype='i1',shape=(N,8))
core=np.memmap(P/'material/core-mask.u8',mode='r',dtype='u1',shape=N)
chart={}
for a,b,c in M['chart_edges_and_initial_outward_thirds']:
 x,y=np.searchsorted(keys,np.array([int(a),int(b)],dtype='u8'))
 assert keys[x]==int(a) and keys[y]==int(b) and core[x] and core[y]
 sx=np.where(edges[x]==y)[0]; sy=np.where(edges[y]==x)[0]
 assert len(sx)==len(sy)==1
 assert electric[x,sx[0]]==c and electric[y,sy[0]]==-c
 chart[(a,b)]=int(c)
faces=[]
byedge=defaultdict(list)
for n,vs in enumerate(M['declared_faces_by_offset']):
 face=[]
 for a,b in zip(vs,vs[1:]+vs[:1]):
  e=tuple(sorted((a,b),key=int))
  s=1 if (a,b)==e else -1
  face.append((e,s))
  byedge[e].append((n,s))
 assert all(e in chart for e,_ in face)
 faces.append(face)
bfield=[0]*len(faces)
history=[[],[]]
receivers=[tuple(e) for e in M['receivers_by_offset']]
for i,line in enumerate((P/'face-field'/'ticks.ndjson').open()):
 row=json.loads(line)
 outward=[int(num,16) for num in row['outward_numerators_hex']]
 assert i==row['tick'] and [chart[p] for p in receivers]==outward
 assert [-int(num,16) for num in row['peer_numerators_hex']]==outward
 for h,n in zip(history,outward): h.append((n>0)-(n<0))
 binterim=[b+sum(chart[e]*s for e,s in face) for b,face in zip(bfield,faces)]
 chart={ e:9*value-sum(binterim[n]*s for n,s in byedge[e]) for e,value in chart.items() }
 bfield=[9*x for x in binterim]
assert [sum(a!=b for a,b in zip(q,q[1:])) for q in [[x for x in h if x] for h in history]]==[717,869]
print('Checked opposite signed native initial readings for 193 Level202 seam edges, exact integer first-order recurrence and opposite peer signs through 3,001 ticks for two receiver seams. Reproduced 717,869 nonzero sign changes.')
