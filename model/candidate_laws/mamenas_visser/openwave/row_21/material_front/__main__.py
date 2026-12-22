"""Enumerate the ordinary three-comparison instrument on every directed shortest path."""
import argparse
from functools import cache
from hashlib import sha256
from itertools import pairwise, product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import turn_reader
from ...row_20.experiment import routes


HERE = Path(__file__).resolve().parent
EDGES = tuple(e for a,b in law.LABELLING for e in ((a,b),(b,a)))
QUIET = 8
TOL = 1e-11
SWAP = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
SIGNS = np.stack(((np.eye(36)-SWAP)/2, (np.eye(36)+SWAP)/2))
HOST = turn_reader(law.port_vectors()[0],(0,1))[0]


@cache
def density(label):
    if len(label) == 1:
        return HOST if label[0] == 2 else law.SECTORS[label[0]]/3
    code = label[-1]
    ops = law.seam_kraus(EDGES[code//2], math.sqrt(2) if code%2 else 0.)
    return law.channel(ops, density(label[:-1]))


@cache
def pair_sign(a,b):
    p = np.einsum("kij,ji->k", SIGNS, np.kron(density(a),density(b))).real
    if abs(p.sum()-1)>1e-13 or np.min(p)<-1e-13:
        raise ArithmeticError("incomplete two-register SWAP comparison")
    p[np.abs(p)<1e-14] = 0
    return p/p.sum()


@cache
def code_law(a,b):
    aa,bb,ab = pair_sign(a,a), pair_sign(b,b), pair_sign(a,b)
    return np.array([aa[i]*bb[j]*ab[k] for i,j,k in product(range(2),repeat=3)])


def active(code):
    return code!=QUIET and (code//4 + (code//2)%2 - 2*(code%2) > 0)


def experiment(path,bit,*,reverse=False,cut=None):
    """A fixed-order local circuit. The terminal observer receives only its own incident word."""
    initial = [(2,)]*12
    initial[path[0]] = (bit,)
    branches = [(1.,initial,0,QUIET)]
    hops = list(enumerate(pairwise(path)))
    if reverse:
        hops.reverse()
    receiver = path[-1]
    for j,edge in hops:
        a,b = edge
        token = 2*EDGES.index(edge)
        new = []
        for weight,stock,word,record in branches:
            if j == cut:
                new.append((weight,stock,9*word+QUIET,QUIET if receiver in edge else record))
                continue
            for code,p in enumerate(code_law(stock[a],stock[b])):
                if p==0:
                    continue
                out = stock.copy()
                turn = token+int(active(code))
                out[a] = (*stock[a],turn)
                out[b] = (*stock[b],turn)
                new.append((weight*p,out,9*word+code,code if receiver in edge else record))
        branches = new
    obs = np.zeros(9)
    words = {}
    for w,_,word,record in branches:
        obs[record] += w
        words[word] = words.get(word,0.)+w
    if abs(obs.sum()-1)>1e-12:
        raise ArithmeticError("terminal histogram loses launches")
    return obs,[[k,v] for k,v in sorted(words.items())]


def calibrated_edges():
    vs = law.port_vectors()[0]
    axis = vs[0]+vs[1]
    axis /= np.linalg.norm(axis)
    out = {}
    for edge in EDGES:
        u,v = vs[list(edge)]
        rv = -law.THETA * (math.sqrt(2)*(u+v)/4 + np.cross(u,v)/4)
        gamma = np.linalg.norm(rv)
        # h . R h for a real unit vector, from Rodrigues' formula.
        cosine = math.cos(gamma)+(1-math.cos(gamma))*float(axis@(rv/gamma))**2
        predicted = (1-cosine**2)/2
        x = density((2,2*EDGES.index(edge)+1))
        overlap = law.probability(x,HOST)
        leakage = law.probability(x,law.SECTORS[1])
        if abs((1-overlap)/2 - predicted)>TOL or leakage>TOL:
            raise ArithmeticError(f"held calibration rejected on {edge}")
        out[edge] = (predicted,[overlap,1-overlap-leakage,leakage])
    return out


def activation(law_record):
    return sum(p for code,p in enumerate(law_record) if active(code))


def bhattacharyya_starts(p0,p1):
    if p1==p0:
        return None
    loss = .5*((math.sqrt(p1)-math.sqrt(p0))**2
               + ((p1-p0)/(math.sqrt(1-p0)+math.sqrt(1-p1)))**2)
    return math.ceil(math.log(.01/600)/math.log1p(-loss))


def extra_channels():
    path = (0,1,8,3)
    first = [experiment(path[:2],b)[0] for b in (0,1)]
    # Receiver at 3 is untouched at appointment one. In this changed read,
    # its local inbox is additionally sent the remote source-seam code.
    early_bit = [activation(table) for table in first]
    # A second counterfactual outsources the private bit to the scheduler.
    # Either selected remote seam sees two equal, unturned material stocks.
    local_word = code_law((2,),(2,)).tolist()
    return {"route":path,"depth_one_without_broadcast_no_contact_by_bit":[1.,1.],
            "global_first_word_made_available_to_remote_station":first,
            "broadcast_early_active_by_bit":early_bit,
            "broadcast_total_variation":float(np.abs(first[1]-first[0]).sum()/2),
            "source_consulting_coordinator_offers_by_bit":[[3,2],[3,4]],
            "coordinator_address_total_variation":1.,
            "coordinator_local_sign_law_common_to_both_bits":local_word}


def run():
    digest = sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()
    if digest != (HERE/"DESIGN.sha256").read_text().split()[0]:
        raise ValueError("protocol hash mismatch")
    cal = calibrated_edges()
    records = []
    summaries = []
    for shell in routes():
        distances, banks = [], []
        for path in shell:
            edges = list(pairwise(path))
            forward = [experiment(path,bit) for bit in (0,1)]
            p = [activation(terminal) for terminal,_ in forward]
            g = math.prod(cal[e][0] for e in edges[:-1])
            tv = .5*np.abs(forward[1][0]-forward[0][0]).sum()
            if max(abs(p[0]-g/3),abs(p[1]-g/2),abs(tv-g/6))>TOL:
                raise ArithmeticError(f"local receiver rejects finite relay theorem on {path}")
            reverse = [experiment(path,bit,reverse=True)[0] for bit in (0,1)]
            if len(edges)>1 and not np.allclose(*reverse,rtol=0,atol=TOL):
                raise ArithmeticError("reverse-order receiver distinguishes the remote bit")
            cuts = []
            for j in range(len(edges)):
                terminal = [experiment(path,b,cut=j)[0] for b in (0,1)]
                if not np.allclose(*terminal,rtol=0,atol=TOL):
                    raise ArithmeticError(f"cut {j} transmits on {path}")
                cuts.append(terminal[0])
            count = bhattacharyya_starts(*p)
            distances.append(tv)
            if count is not None:
                banks.append(count)
            records.append({
                "route":path,"forward_local_codes_by_bit":[x[0] for x in forward],
                "forward_nonzero_word_id_and_weight_by_bit":[x[1] for x in forward],
                "activation_by_bit":p,"local_total_variation":tv,"geometric_prediction":g/6,
                "bank_size_99_percent_family":count,
                "reversed_local_codes_by_bit":reverse,
                "cut_local_codes_common_to_both_bits_by_cut":cuts,
            })
        summaries.append({"depth":len(shell[0])-1,"routes":len(shell),
                          "positive_above_1e-11":sum(x>TOL for x in distances),
                          "gap_minimum":min(distances),"gap_maximum":max(distances),
                          "smallest_bank":min(banks) if banks else None,
                          "largest_bank":max(banks) if banks else None})
    return {"schema":"ordinary-material-front-v1","design_sha256":digest,
            "source":"first or second tracial triplet","host":"signed donor on (0,1)",
            "code_order":"4*AAplus+2*BBplus+ABplus; 8 = no local comparison",
            "complete_forward_word":"Base 9 in chronological order with fixed route length and omitted zero weights",
            "numeric_absolute_tolerance":TOL,"summary":summaries,
            "calibrations":[[list(e),*v] for e,v in cal.items()],
            "additional_communication_controls":extra_channels(),"paths":records}


def normalize(v):
    if isinstance(v,dict):
        return {k:normalize(x) for k,x in v.items()}
    if isinstance(v,(list,tuple,np.ndarray)):
        return [normalize(x) for x in v]
    if isinstance(v,(float,np.floating)):
        return round(float(v),14) or 0.
    if isinstance(v,np.integer):
        return int(v)
    return v


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--check",action="store_true")
    flags.add_argument("--write",action="store_true")
    args = parser.parse_args()
    record = normalize(run())
    payload = json.dumps(record,separators=(",",":"),allow_nan=False)+"\n"
    output = HERE/"results.json"
    if args.check:
        if output.read_text()!=payload:
            raise SystemExit("material-front records differ")
        print("material_front: reproduced results.json")
    elif args.write:
        output.write_text(payload)
    else:
        print(json.dumps(record["summary"],indent=2))
