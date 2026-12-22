"""Present the source-matched neutral emission to the actual one-mark donor stocks."""
import argparse
import gzip
from hashlib import sha256
import json

import numpy as np

from ...row_02.recoil_interference.measure import FORMATION, recovered, sphere
from .measure import HERE, I, N, SIGNS, SWAP, actual_source, bank, law, references


def charge_outputs(incoming, charged):
    """Read both sectors and the circular/axial line wherever the mark arrives."""
    modes = references()[0][1][0]
    effects = [np.outer(u,u.conj()) for u in modes.T]
    clear = law.SECTORS[0]
    forms = [np.kron(clear,a) for a in effects]+[np.kron(a,clear) for a in effects]
    joint = np.kron(incoming,charged)
    out = []
    for idx,s in enumerate(SIGNS):
        amp = (joint+s*SWAP@joint)/2
        k = law.pair_kraus(law.seam_kraus((1,5),np.sqrt(2) if idx else 0))
        rho = law.channel(k,np.outer(amp,amp.conj()))
        out.append([law.probability(rho,m) for m in forms])
    return np.asarray(out)


def run():
    data = (sphere.HERE/"formation.json.gz").read_bytes()
    assert sha256(data).hexdigest()==FORMATION
    sources = []
    for level, region in json.loads(gzip.decompress(data))["levels"].items():
        for cell in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(cell))==1:
                port,ring,stocks = recovered(cell)
                assert port==ring[0] and abs(np.linalg.norm(stocks[0][3:])-1)<1e-12
                sources.append(([level,cell["cell"],port],stocks[0]))
    assert len(sources)==18
    modes = references()[0][0][0]
    emitted = actual_source("emitted")[3]
    stations = []
    for seed in (241151,241153):
        rng = np.random.default_rng(seed)
        rows = []
        for origin,mark in sources:
            laws = [charge_outputs(u,mark) for u in modes.T]
            np.testing.assert_allclose(laws[0],laws[2],rtol=0,atol=1e-12)
            np.testing.assert_allclose(laws[1],laws[2],rtol=0,atol=1e-12)
            standards = [bank(rng,t,N).tolist() for t in laws]
            src = bank(rng,emitted,N)
            detections = [bank(rng,laws[2],int(n)).tolist() for n in src[:,1,2]]
            rows.append(dict(origin=origin,calibrations=standards,source=src.tolist(),
                             charge_and_line_by_source_sign=detections))
        stations.append(rows)
    return dict(formation_sha256=FORMATION,shots=N,stations=stations)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    doc=json.dumps(run(),separators=(",",":"))+"\n"
    path=HERE/"formed_counts.json"
    if args.write:
        path.write_text(doc)
    elif doc!=path.read_text():
        raise SystemExit("Formed-target records differ")
