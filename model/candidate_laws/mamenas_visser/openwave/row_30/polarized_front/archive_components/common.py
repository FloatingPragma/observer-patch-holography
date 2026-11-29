from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[6]
FORMATION=ROOT/"model/experiments/mamenas_visser_formation"


def archives(folder):
    baseline=(FORMATION/"manifest.json").read_bytes()
    if (folder/"manifest.json").read_bytes()!=baseline:raise ValueError("archive manifest differs from the checked-in original")
    m=json.loads(baseline)
    for name in ("protocol.json","reader.py"):
        z=(folder/name).read_bytes()
        authority=m["files"][name]
        if len(z)!=authority["bytes"] or sha256(z).hexdigest()!=authority["sha256"]:raise ValueError(name)
        if name=="reader.py" and z!=(FORMATION/name).read_bytes():raise ValueError("checked-in recursive reader differs")
    return m,json.loads((folder/"protocol.json").read_bytes()),sha256(baseline).hexdigest()


def frame():
    vectors,conj=law.port_vectors()
    generators=law.generators(vectors,conj)
    symbols=np.sign(vectors)*np.where(abs(vectors)>1,2,1)
    symbols=symbols.astype(int).tolist()
    opposite={}
    err=0.
    for p in range(12):
        for q in range(12):
            mean,comm=law.seam_terms(generators[p],generators[q])
            iszero=all(np.count_nonzero(x)==0 for x in (mean,comm))
            opp=all(a==-b for a,b in zip(symbols[p],symbols[q],strict=True))
            if opp!=iszero:raise ArithmeticError("native generator cut disagrees with symbolic antipodes")
            if opp:
                opposite[p]=q
                for s in (0.,.25,.75,2**.5):
                    err=max(err,float(np.max(abs(law.seam_unitary((mean,comm),s)-np.eye(6)))))
    if len(opposite)!=12 or err:raise ArithmeticError("defective antipodal calibration")
    return {"golden_frame":symbols,"antipodes":[opposite[i] for i in range(12)],
            "ordered_pairs_audited":144,"max_inert_service_error":err}


def result_file(path,data,write):
    result=json.dumps(data,indent=2,allow_nan=False)+"\n"
    if write:path.write_text(result)
    elif result!=path.read_text():raise ValueError(f"changed {path.name}")
    else:print("Reproduced",path.name,flush=True)
