"""Offline author replay of the complete bulk orbital instrument."""
import argparse
import json
from pathlib import Path
import numpy as np
from model.executable_model import carrier
from .bulk import ORIGINAL,PILOTS,run_board
from .fixed_calendar import compare
from .gate import BETA,acquire
from .headline import certify
HERE=Path(__file__).resolve().parent


def run(mutate=False):
    local={}
    for lab in (311823,311857):
        gate=acquire(lab,mutate)
        rng=np.random.default_rng([lab,31003])
        p=gate['preparations']['left']['words']
        # Individual complete readiness words around observed live contacts.
        # Generate the native live output directly, independently of count banks.
        from .gate import branches,B
        maps,_,_=branches(without_turn=mutate)
        ps=np.array([np.linalg.norm(x@B)**2 for x in maps.values()])
        examples=[]
        for _ in range(128):
            code=gate['word_labels'][rng.choice(len(ps),p=ps/ps.sum())]
            tapes=[]
            for _ in range(1 if code=='even_stop' else 3):
                signs=[]
                while True:
                    a,b=rng.random(2)<1/3
                    word=2*int(a)+int(b)
                    signs.append(word)
                    if word==3: break
                tapes.append(signs)
            examples.append([code,tapes])
        gate['complete_examples']=examples
        local[str(lab)]=gate
    result={'beta':BETA,'original_starts_per_moving_quadrature':ORIGINAL,
            'pilot_pairs_per_public_bank':PILOTS,'local_gate':local,'boards':{}}
    if mutate:
        # Stop immediately if the actual altered operation fails the native local gate.
        certify(result)
        raise RuntimeError('hostile spatial gate passed')
    for b in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        result['boards'][str(b.cells)]=run_board(b)
    return result


def rounddata(v):
    if isinstance(v,(float,np.floating)):
        return float(format(v,'.12g')) or 0.
    if isinstance(v,(np.integer,)):
        return int(v)
    if isinstance(v,dict):
        return {k:rounddata(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):
        return [rounddata(x) for x in v]
    return v


if __name__=='__main__':
    p=argparse.ArgumentParser()
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--check',action='store_true')
    mode.add_argument('--write',action='store_true')
    mode.add_argument('--mutate',action='store_true')
    a=p.parse_args(); f=HERE/'results.json'
    try:
        if a.write or a.check or a.mutate:
            d=rounddata(run(a.mutate))
            content=json.dumps(d,indent=1,allow_nan=False)+'\n'
            if a.check:
                compare(d,json.loads(f.read_text()))
        else:
            d=json.loads(f.read_text())
        summary=certify(d)
        if a.write: f.write_text(content)
        print(json.dumps(summary,indent=2))
    except (AssertionError,ValueError) as e:
        raise SystemExit('FAIL: '+str(e))
