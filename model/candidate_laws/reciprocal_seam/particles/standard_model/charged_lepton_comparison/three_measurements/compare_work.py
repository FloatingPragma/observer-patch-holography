"""Compare stationary work and recoil on the same three charged launch preparations."""
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ..face import MANIFEST, RUN, digest


HERE = Path(__file__).resolve().parent
OFFSETS = (1365534112, 1365534480, 1365534656)
SPECTRUM = (sp.Integer(5), sp.sqrt(5), sp.Integer(-1), -sp.sqrt(5))


def number(value):
    value = sp.radsimp(sp.simplify(value))
    return dict(exact=str(value), value=float(value))


def archive(observations, verify_files):
    """Check reciprocal ports and the original third observer on the actual three-station path."""
    run = observations/RUN
    material = run/"material"
    assert digest(run/"manifest.json") == MANIFEST
    reg = json.loads((run/"manifest.json").read_bytes())
    size = reg["owners"]
    hashes = {}
    def array(file,kind,width=1):
        path = material/file
        entry = reg["files"][f"{RUN}/material/{file}"]
        assert path.stat().st_size == entry["bytes"]
        if verify_files:
            assert digest(path) == entry["sha256"]
        hashes[file] = entry["sha256"]
        return np.memmap(path,mode="r",dtype=kind,shape=(size,width) if width>1 else (size,))
    ids = array("keys.u64","<u8")
    graph, reverse = array("neighbors.u32","<u4",3), array("reverse.u8","u1",3)
    ports, core = array("ports.u8","u1",3), array("core-mask.u8","u1")
    records = array("rows.u8","u1",48)
    matched = array("electric.i8","i1",8)
    rows = [int(np.searchsorted(ids,o)) for o in OFFSETS]
    assert [int(ids[i]) for i in rows] == list(OFFSETS) and all(core[rows])
    edges = []
    for a,b in zip(rows,rows[1:]):
        [s] = np.flatnonzero(graph[a] == b)
        t = reverse[a,s]
        assert graph[b,t]==a and reverse[b,t]==s and matched[a,s]==-matched[b,t]
        edges.append([int(ports[a,s]),int(ports[b,t])])
    s,r = rows[:2]
    [slot] = np.flatnonzero(graph[s] == r)
    back = reverse[s,slot]
    assert int(records[s,4+slot])&3==0 and int(records[r,4+back])&3==2
    assert records[s,22]==1 and int(records[s,34])&3==2 and int(records[s,36])&1==0
    terminal_slot = records[s,23]
    observer, t = graph[s,terminal_slot], reverse[s,terminal_slot]
    assert core[observer] and int(ids[observer])==1365534115
    raw, corrected = (int(k) for k in records[s,35:37])
    assert records[observer,37+t]==16+2*(raw&1)+(corrected&1) and records[r,46]==(raw>>1)+2*(corrected>>1)
    assert np.array_equal(matched[s,3:5],-matched[observer,3:5])
    return dict(run=RUN, release=reg["release"],manifest_sha256=MANIFEST, file_hashes=hashes,
                owners=list(OFFSETS), rows=rows, mouth_pairs=edges, source_lower_Z_copy=int(ids[observer]))


def band_projectors(adj):
    identity = sp.eye(12)
    out = {}
    for level in SPECTRUM:
        p = identity
        for other in SPECTRUM:
            if other != level:
                p = p*(adj-other*identity)/(level-other)
        p = p.applyfunc(sp.simplify)
        assert (adj*p-level*p).applyfunc(sp.simplify) == sp.zeros(12) and p==p.T
        out[level] = p
    assert sum(out.values(),sp.zeros(12)).applyfunc(sp.simplify) == identity
    return out


def measure(record):
    adjacency = sp.zeros(12)
    for i,j in CELL_SEAMS:
        adjacency[i,j]=adjacency[j,i]=1
    projectors = band_projectors(adjacency)
    (left,entry),(exit_port,right) = record["mouth_pairs"]
    assert (left,entry,exit_port,right)==(8,10,3,0)
    # The band is acquired with the gateways parked. The release opens both.
    lap = 5*sp.eye(12)-adjacency
    h = sp.diag(lap,lap,lap)/2  # uniform closed-stock contact work has been subtracted
    for i,j in [(left,12+entry),(12+exit_port,24+right)]:
        u = sp.eye(36)[:,i]-sp.eye(36)[:,j]
        h += u*u.T/2
        h[i,i] += KAPPA
        h[j,j] += KAPPA
    position = sp.diag(*(i//12 for i in range(36)))
    current = sp.I*(h*position-position*h)
    # A physical comparison: an adjacent odd pair in the same energy band
    # that has zero reading at both middle mouths. Choose by port order only.
    edge = next((a,b) for a,b in CELL_SEAMS if all(
        P[m,a]==P[m,b] for P in projectors.values() for m in (entry,exit_port)))
    assert edge == (1,5)
    eye = sp.eye(12)
    inner = lambda u,v: (u.conjugate().T*v)[0]
    rows, works, inverses = [], [], []
    for level in SPECTRUM[1:]:
        p = projectors[level]
        central_preparations = {"inlet":eye[:,entry], "odd_pair":eye[:,edge[0]]-eye[:,edge[1]],
                                "even_pair":eye[:,edge[0]]+eye[:,edge[1]]}
        row = {}
        for label, mid in central_preparations.items():
            components = [p*eye[:,left],p*mid,p*eye[:,right]]
            normalized = [v/sp.sqrt(sp.simplify(inner(v,v))) for v in components]
            def meter(phase,observable=h):
                v = sp.Matrix.vstack(*(a*phase**j for j,a in enumerate(normalized)))
                # There is probability one third at each owner. The same common
                # electric and uniform-contact energies cancel from all these differences.
                return sp.simplify(sp.expand_complex(inner(v,observable*v))/3)
            e0, e90, e180 = map(meter,(1,sp.I,-1))
            curvature = sp.simplify((e180-e0)/2)
            assert sp.simplify(e90-e0-curvature)==0
            v0 = sp.Matrix.vstack(*normalized)
            if label=="inlet":
                variance = sp.simplify(inner(h*v0,h*v0)/3-e0**2)
                assert variance.is_positive
                works.append(e0)
                inverses.append(sp.simplify(1/curvature))
                row["zero_impulse_energy_variance"] = number(variance)
                # Compare simultaneous current and work on two fresh boosts without
                # converting an imposed phase into a putative physical momentum.
                phases = [(sign+sp.I*sp.sqrt(3))/2 for sign in (1,-1)]
                currents = [meter(z,current) for z in phases]
                gains = [sp.simplify(meter(z)-e0) for z in phases]
                assert sp.simplify(currents[1]-currents[0]) == 0
                assert sp.simplify(currents[0]-sp.sqrt(3)*curvature/2) == 0
                assert [sp.simplify(v/curvature) for v in gains] == [sp.Rational(1,2), sp.Rational(3,2)]
                row["equal_current_control"] = dict(angles=["pi/3","2*pi/3"],
                    currents=list(map(number,currents)),work_increases=list(map(number,gains)))
            if label=="odd_pair":
                assert normalized[1][entry]==0 and normalized[1][exit_port]==0 and curvature==0
            row[label] = dict(band_acceptance_at_middle=number(inner(p*mid,p*mid)/inner(mid,mid)),
                              zero_impulse_work=number(e0),work_curvature=number(curvature))
        rows.append(dict(adjacency_level=str(level), rank=int(p.trace()),measurements=row))

    scale = sp.simplify((works[1]-works[0])/(inverses[1]-inverses[0]))
    offset = sp.simplify(works[0]-scale*inverses[0])
    prediction = sp.simplify(offset+scale*inverses[2])
    residual = sp.simplify(works[2]-prediction)
    assert scale.is_negative and residual.is_negative
    # Calibration control through the same two-point inference, holding channel three back.
    planted = [3+2*m for m in inverses]
    ctrl = sp.simplify((planted[1]-planted[0])/(inverses[1]-inverses[0]))
    assert ctrl==2 and sp.simplify(planted[0]+ctrl*(inverses[2]-inverses[0])-planted[2])==0
    phase_calibration = []
    for sign in (1,-1):
        z = (sign+sp.I*sp.sqrt(3))/2
        # Independent dimer with the same relative input phase. Read the odd
        # exchange effect and the left port after a calibrated half exchange.
        odd = sp.simplify(abs(1-z)**2/4)
        half_left = sp.simplify(abs(1-sp.I+(1+sp.I)*z)**2/8)
        assert sp.simplify((1-2*odd)+sp.I*(1-2*half_left)-z)==0
        phase_calibration.append(dict(odd_probability=number(odd),left_after_half=number(half_left)))
    return dict(archive=record, odd_pair_ports=edge, bands=rows, inverse_curvatures=list(map(number,inverses)),
                fit=dict(scale=number(scale),offset=number(offset),held_work_prediction=number(prediction),
                         held_work_observed=number(works[2]),residual=number(residual)),
                calibration_control=dict(common_offset=3, common_scale=2, held_error=0),
                equal_current_phase_calibrations=phase_calibration)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations",type=Path)
    parser.add_argument("--verify-files",action="store_true",help="Rehash the seven full native arrays.")
    args = parser.parse_args()
    print(json.dumps(measure(archive(args.observations,args.verify_files)),indent=2))
