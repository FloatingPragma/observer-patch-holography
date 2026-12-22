"""Acquire the finite flux experiment or compare its complete portable receipt."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import contacts,field,geometry,source_tests

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[5]
DEPS=(
    'model/candidate_laws/mamenas_visser/candidate.py','model/executable_model/carrier.py',
    *('model/executable_model/carriers/FEDERATION_LEVEL'+str(i)+'.npz' for i in range(3)),
    'model/candidate_laws/mamenas_visser/openwave/observer_metrology/mediated_exchange/instrument.py',
    'model/candidate_laws/mamenas_visser/openwave/observer_metrology/mediated_exchange/RESULTS.json',
    'model/candidate_laws/mamenas_visser/openwave/row_31/spectral_audit/source_check.py',
    'model/candidate_laws/mamenas_visser/openwave/row_22/gauss_link/README.md',
    'model/candidate_laws/mamenas_visser/openwave/row_22/native_separation/METHOD_NOTE.md',
    'model/candidate_laws/mamenas_visser/openwave/row_22/bulk_response/PROOF.md',
    'model/candidate_laws/mamenas_visser/openwave/row_09/packet_charge/README.md',
    'model/candidate_laws/mamenas_visser/openwave/observer_metrology/charge_radius/README.md',
    'Lean/Screen/DiscreteGauss.lean','paper/tex_fragments/NATIVE_QUANTUM_GAUSS.tex')


def portable(x):
    if isinstance(x,dict):return {k:portable(v) for k,v in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)):return [portable(v) for v in x]
    if isinstance(x,(complex,np.complexfloating)):return [portable(x.real),portable(x.imag)]
    if isinstance(x,(float,np.floating)):
        result=round(float(x),11)
        return result if result else 0.0
    if isinstance(x,np.integer):return int(x)
    return x


def run():
    g=[geometry.geometry(i) for i in range(3)]
    routes=[geometry.audit_routes(x) for x in g]
    systems={}
    for board,(_,hardware) in zip(g,routes):
        systems[str(board['n'])]={'edges':board['edges'],'faces':board['faces'],'gateways':[board['gates'][e] for e in board['edges']],
                    'cycle_space_rank':geometry.rank(board['fm']),'routing':hardware}
    labs={}
    for seed in contacts.LABS:
        rng=np.random.default_rng(seed)
        pulse,frame,V=contacts.writer(rng);energy=contacts.energy_meter(rng,frame)
        readings={}
        for board,(offers,_) in zip(g,routes):
            readings[str(board['n'])]={'held_work':field.tables(board,pulse,energy,rng),
                'source_transport':field.motion(board,offers,pulse,rng)}
        labs[str(seed)]={'writer':pulse,'meter':energy,'hardware':source_tests.hardware(pulse,frame,V,energy,rng),
                         'boards':readings,'finite20_closed_face_bath':field.bath(g[0],rng)}
    return {'simulation':'finite calibrated Mamenas–Visser law on retained material','pilots':contacts.PILOTS,
            'local_originals':contacts.SHOTS,'Ramsey_originals':2**44,'geometry':systems,'stations':labs}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    v=p.add_mutually_exclusive_group(required=True)
    v.add_argument('--write',action='store_true');v.add_argument('--check',action='store_true');v.add_argument('--mutate',action='store_true')
    args=p.parse_args()
    if args.mutate:
        report,_,_=contacts.writer(np.random.default_rng(contacts.LABS[0]),park_visitor=True)
        minus,plus=report['contacts']['charged_neutral']['original'][0]['sharp_minus_plus']
        if minus/(minus+plus)<.99:
            raise SystemExit(f'Parked native visitor rejected: observed {minus} odd of {minus+plus} original links.')
        raise ValueError('the physically parked rail wrote a charged sign')
    d=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    inputs={'repo_files':{f:d(ROOT/f) for f in DEPS},'registered_local_inputs':{f:d(HERE/f) for f in ('DESIGN.md','REALIZATION.md','STORAGE_PROTOCOL.md')}}
    for file,doc in [('INPUT.json',inputs),('RECORDS.json',run())]:
        data=json.dumps(portable(doc),indent=1,sort_keys=True,allow_nan=False)+'\n';path=HERE/file
        if args.write:path.write_text(data)
        elif path.read_text()!=data:raise SystemExit(file+' differs from exact source replay')
        print(file,d(path))


if __name__=='__main__':main()
