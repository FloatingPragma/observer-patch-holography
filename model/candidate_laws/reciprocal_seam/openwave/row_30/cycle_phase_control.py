"""Two real Level 202 circuits, an occupied neutral tag, and independent signed meters."""
import argparse
from collections import deque
from hashlib import sha256
import json
from math import acos, log, sin, sqrt
from pathlib import Path
import subprocess

import numpy as np
import sympy as sp

from .orientation_transport import signed_service


HERE = Path(__file__).resolve().parent
CAMERA = HERE.parents[5] / "large-defect-collider/docs/LSS/data/player-electric/face.json"
OUT = HERE / "cycle-phase-control.json"
START, PARTNER = 1597173422, 1597173417
SHOTS = 2**22
SEED = 202612031330


def shortest(graph, start, end, blocked):
    queue = deque([start])
    previous = {start: None}
    while queue:
        node = queue.popleft()
        if node == end:
            path = []
            while node is not None:
                path.append(node)
                node = previous[node]
            return path[::-1]
        for peer in graph[node]:
            if peer not in previous and peer not in blocked:
                previous[peer] = node
                queue.append(peer)
    return None


def circuits():
    rows = {r[0]:r for r in json.loads(CAMERA.read_text())["nodes"]}
    graph = {x:sorted(y for j,y in enumerate(r[4]) if y in rows and y!=PARTNER and r[6][j]>>4!=3)
             for x,r in rows.items() if x!=PARTNER}
    first,second = graph[START]
    distances = {START:0}
    queue = deque([START])
    while queue:
        x = queue.popleft()
        if distances[x] == 16:
            continue
        for y in graph[x]:
            if y not in distances:
                distances[y] = distances[x]+1
                queue.append(y)
    found = {}
    # Pick routes from wiring before building any propagator. The two branches
    # reach the same target on internally disjoint paths from the birth site.
    for far in sorted(distances, key=lambda x:(distances[x],x)):
        if distances[far] < 3:
            continue
        p = shortest(graph,first,far,{START,second})
        if p is None:
            continue
        q = shortest(graph,second,far,set(p[:-1])|{START})
        if q is None:
            continue
        ring = [START]+p+q[-2::-1]
        if len(ring) in (24,48):
            found.setdefault(len(ring),ring)
        if len(found)==2:
            return [found[24],found[48]]
    raise ValueError("Both predeclared enrolled ring lengths were not found")


def layer(n, parity, gate):
    out = np.zeros((n,n),dtype=complex)
    for i in range(parity,n,2):
        idx=[i,(i+1)%n]
        out[np.ix_(idx,idx)] = gate
    return out


def rotate(angle):
    # Contract the native staged write, intervening supplied equal-coin head
    # rotation, and reversal. Both possible stock orders have charge zero.
    arms = signed_service((4,0),(angle,angle))
    assert arms[None,1] == sp.zeros(2)
    expected=sp.eye(2)*sp.cos(angle)-sp.I*sp.Matrix([[0,1],[1,0]])*sp.sin(angle)
    assert (arms[None,0]-expected).applyfunc(sp.simplify) == sp.zeros(2)
    return np.asarray(arms[None,0],dtype=complex)


def native_matrix(outputs):
    gate = np.zeros((2,2),dtype=complex)
    for column,words in enumerate(outputs):
        gate[words.index(4),column]=1
    return gate


def rounded(x):
    return round(float(x),10)


def testing(n, angles, native, mode, rng):
    dimers=n//2
    a,b=angles
    if mode=="mixed":
        even,odd=rotate(a),rotate(b)
    elif mode=="one_mixer":
        even,odd=native["repair"],rotate(b)
    else:
        even=odd=native[mode]
    E,O=layer(n,0,even),layer(n,1,odd)
    U=O@E
    assert np.allclose(U.conj().T@U,np.eye(n),rtol=0,atol=5e-14)
    shift=layer(n,1,native["exchange"])@layer(n,0,native["exchange"])
    def acquire(value):
        p=np.clip((1+value)/2,0,1)
        h=int(rng.binomial(SHOTS,p))
        return h,2*h/SHOTS-1
    move = U[:,0]
    dist=abs(move)**2
    markov=abs(O)**2@abs(E)**2
    reverse = abs(E.conj().T)**2@abs(O.conj().T)**2
    echoed=reverse@reverse@markov@markov
    recorded, count_rows = [], []
    # The spatial meter tests an independently booked two-hop translation.
    # Time meters compare actual one-, two-, and three-period returns with
    # bypass on separate copies. The reduction receives counts, not wave labels.
    registered = rng.permutation(dimers//2+1)
    for j in registered:
        k=2*np.pi*j/dimers
        v=np.zeros(n,dtype=complex); v[::2]=np.exp(-1j*k*np.arange(dimers))/sqrt(dimers)
        tr=np.vdot(v,shift@v)
        sX,sY=acquire(tr.real),acquire(tr.imag)
        raw=[(sX[0],sY[0])]
        cur=v.copy()
        observed_time=[]
        for _ in range(3):
            cur=U@cur
            h,t=acquire(np.vdot(v,cur).real)
            raw.append(h);observed_time.append(t)
        # A travelling-sublattice launch has one translation eigenvalue.
        # A standing combination of two time bands can supply the same real
        # cosines. We only identify the principal unsigned quasifrequency.
        theta=acos(np.clip(observed_time[0],-1,1))
        recovered_k=float(np.angle(sX[1]+1j*sY[1]))
        if mode=="mixed":
            C=float(sp.cos(a)*sp.cos(b))-float(sp.sin(a)*sp.sin(b))*sX[1]
        elif mode=="one_mixer":
            C=float(sp.cos(b))
        elif mode=="exchange":
            C=sX[1]
        else:
            C=1.
        forecasts=[C,2*C*C-1,4*C**3-3*C]
        recorded.append({"emitter_winding":int(j),"k_from_translation_XY":rounded(abs(recovered_k)),
            "cos_k_from_spatial_counts":rounded(sX[1]),"theta_from_time_counts":rounded(theta),
            "three_time_cosines":list(map(rounded,observed_time)),
            "absolute_forecast_residuals":list(map(rounded,np.abs(np.array(forecasts)-observed_time))),
            "raw_positive_counts":{"shift_X":raw[0][0],"shift_Y":raw[0][1],"time_X_1_2_3":raw[1:]}})
        count_rows.append(raw)
    rows=sorted(recorded,key=lambda r:r["emitter_winding"])
    return {"name":mode,"sites":n,"every_principal_winding":rows,
            "probability_leave_birth_after_one_complete_period":rounded(1-dist[0]),
            "two_period_drive_then_exact_reverse_return":rounded(abs((U.conj().T@U.conj().T@U@U)[0,0])**2),
            "same_reverse_after_each_site_is_copied":rounded(echoed[0,0]),
            "one_period_localized_distribution":{str(i):rounded(p) for i,p in enumerate(dist) if p>1e-15}}


def run():
    rings=circuits()
    audit=json.loads(subprocess.check_output(["node",str(HERE/"cycle_kernel.mjs")],
        input=json.dumps(rings).encode()))
    assert audit["cameraSHA256"]==sha256(CAMERA.read_bytes()).hexdigest()
    native={k:native_matrix(v) for k,v in audit["stockGateOutputs"].items()}
    settings=(sp.pi/6,sp.pi/3)
    rng=np.random.default_rng(SEED)
    panels=[testing(len(r),settings,native,arm,rng) for r in rings
            for arm in ("mixed","one_mixer","exchange","repair")]
    # Bound all estimated signed means simultaneously. Forecasts at lag j
    # are Chebyshev polynomials with Lipschitz constant <=j² on [-1,1].
    count=5*sum(len(p["every_principal_winding"]) for p in panels)
    eps=sqrt(2*log(2*count/.01)/SHOTS)
    for panel in panels:
        scale = float(sin(float(settings[0]))*sin(float(settings[1]))) if panel["name"]=="mixed" else float(panel["name"]=="exchange")
        margins=[eps*(1+scale*j*j) for j in (1,2,3)]
        rows=panel["every_principal_winding"]
        count_good = sum(all(e<=m+1e-9 for e,m in zip(r["absolute_forecast_residuals"],margins)) for r in rows)
        assert count_good==len(rows)
        panel["accepted_independent_clock_vs_spatial_lines"]=count_good
        panel["simultaneous_residual_allowances"]=list(map(rounded,margins))
        if panel["name"] in ("mixed","exchange"):
            bad=0
            for row,wrong in zip(rows,rows[1:]+rows[:1],strict=True):
                c=row["cos_k_from_spatial_counts"]
                predicted=(float(sp.cos(settings[0])*sp.cos(settings[1]))-scale*c) if panel["name"]=="mixed" else c
                bad+=abs(predicted-wrong["three_time_cosines"][0])>margins[0]+1e-9
            panel["cyclically_mispaired_clocks_rejected"]=int(bad)
            assert bad==len(rows)
    return {"kind":"Fresh coherent apparatus on two certified Level 202 cycles; externally scheduled contacts and held references",
        "shots_per_signed_read":SHOTS,"seed":SEED,"signed_means":count,"simultaneous_failure_allowance":0.01,
        "signed_mean_halfwidth":rounded(eps),"counter_semantics":"Synthetic binomial pointer records, independent draws conditional on supplied instruments.",
        "registered_mixer_angles":["pi/6","pi/3"],"wiring_and_native_gates":audit,"panels":panels}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--verify",action="store_true");args=cli.parse_args()
    report=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.verify:
        assert report==OUT.read_text()
        print("Verified both Level 202 circuits, four gate calendars, signed spectra and mispaired clocks.")
    else:
        print(report,end="")
