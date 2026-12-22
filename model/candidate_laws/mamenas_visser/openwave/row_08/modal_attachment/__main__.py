"""Bind native clock counts to independently fixed carrier mode profiles."""
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli

HERE=Path(__file__).resolve().parent
GAPS=HERE.parents[1]/'row_09/native_energy_transfer/results.json'


def exact_profiles():
    root=sp.sqrt(5); phi=(1+root)/2
    edges=list(law.LABELLING); index={e:i for i,e in enumerate(edges)}
    faces=[f for f in combinations(range(12),3) if all(e in index for e in combinations(f,2))]
    c=sp.zeros(20,30)
    for f,(i,j,k) in enumerate(faces):
        for a,b in ((i,j),(j,k),(k,i)):
            c[f,index[tuple(sorted((a,b)))]]=1 if a<b else -1
    raw=law.port_vectors()[0]
    def coordinate(x):
        for value in (sp.S.Zero,sp.S.One,-sp.S.One,phi,-phi):
            if abs(float(value)-x)<1e-12:return value
        raise ArithmeticError('unregistered coordinate')
    r=sp.Matrix([[coordinate(x) for x in row] for row in raw])
    conjugate=r.applyfunc(lambda x:sp.expand(x).subs(root,-root))
    profiles=[]
    for vertices in (r,conjugate):
        rows=[vertices.row(i).cross(vertices.row(j)) for i,j in edges]
        profiles.append(sp.Matrix.vstack(*rows))
    normal=c.T*c; lambdas=[3-root,3+root]
    exact=[]
    for v,l in zip(profiles,lambdas,strict=True):
        residual=(normal*v-l*v).applyfunc(sp.simplify)
        if residual!=sp.zeros(30,3):raise ArithmeticError('canonical profile eigenrelation failed')
        gram=(v.T*v).applyfunc(sp.simplify)
        if gram!=gram[0,0]*sp.eye(3):raise ArithmeticError('anisotropic profile normalization')
        exact.append({'lambda':str(l),'gram_diagonal':str(gram[0,0]),'rank':v.rank(),
                      'normal_eigenrelation_exact':True})
    cross=(profiles[0].T*profiles[1]).applyfunc(sp.simplify)
    if cross!=sp.zeros(3):raise ArithmeticError('the two native representations overlap')
    swapped=max(abs(float(x)) for x in (normal*profiles[0]-lambdas[1]*profiles[0]).applyfunc(sp.simplify))
    signed=c.copy();signed[0,:]=-signed[0,:]
    if signed.T*signed!=normal:raise ArithmeticError('face orientation changed the normal operator')
    broken=c.copy(); broken[0,next(e for e in range(30) if c[0,e]!=0)]*=-1
    broken_residual=max(abs(float(x)) for x in ((broken.T*broken)*profiles[0]-lambdas[0]*profiles[0]).applyfunc(sp.simplify))
    if swapped<1 or broken_residual<1:raise ArithmeticError('geometric integrity controls failed')
    return exact,{'galois_reassignment_eigenrelation_residual':swapped,
                  'face_orientation_normal_unchanged':True,'one_incidence_mutation_residual':broken_residual},edges,faces


def run():
    exact,controls,edges,faces=exact_profiles()
    source=json.loads(GAPS.read_bytes()); lambdas=[3-math.sqrt(5),3+math.sqrt(5)]
    labs=[]
    for lab in source['labs']:
        gaps=[r['positive_gap_interval_99'] for r in lab['gap_calibrations']]
        steps=[[2*(1-math.cos(g))/lambdas[b] for g in interval] for b,interval in enumerate(gaps)]
        continuous=[[g*g/lambdas[b] for g in interval] for b,interval in enumerate(gaps)]
        held=[x*lambdas[1] for x in steps[0]]
        if not held[0]>4 or not steps[0][0]>steps[1][1]:
            raise ArithmeticError('common counting-metric clock was not distinguished')
        labs.append({'seed':lab['seed'],'positive_clock_gap_intervals_99':gaps,
                     'discrete_step_squared_intervals_99':steps,
                     'continuous_clock_scale_squared_intervals_99':continuous,
                     'sector_1_held_stability_product_from_sector_0':held,
                     'common_counting_metric_step_excluded':True})
    return {'schema':'oph.mv.canonical_modal_attachment.v1','law_sha256':sha256(Path(law.__file__).read_bytes()).hexdigest(),
            'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
            'clock_receipt_sha256':sha256(GAPS.read_bytes()).hexdigest(),
            'canonical_edges':edges,'canonical_faces':faces,'exact_profiles':exact,'controls':controls,'labs':labs,
            'scope':'Canonical cross-product profiles and existing native seam clock banks; no spatial field detector attachment.',
            'conclusion':'This profile dictionary and the two native triplet clocks do not share the counting-metric finite Maxwell step. Sector reassignment cannot repair the dictionary while retaining its representation map.'}


if __name__=='__main__':run_cli(__file__,run)
