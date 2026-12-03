"""Clock and compare two returns from a singly tagged, released weak pair."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from .support_recoil import BASE


OUT = Path(__file__).with_name("released-pair-echo.json")
SURVEY = OUT.with_name("narrow-open-release.json")
SHOTS = 1 << 22
LAG = 96
BOUND_CUT = 20.
POINTER_STRENGTH = (.25, 1.)


def open_pair_operator(n, edges):
    """Labelled-stock swaps, then restrict to the antisymmetric sector."""
    states = list(combinations(range(n+1), 2))
    a,b = np.asarray(states).T
    m = len(states)
    index = {xy:i for i,xy in enumerate(states)}
    h = np.zeros((m,m))
    for x,y in edges:
        swap = {x:y,y:x}
        pairs = [(swap.get(i,i),swap.get(j,j)) for i,j in states]
        sign = np.array([1 if i<j else -1 for i,j in pairs])
        dst = [index[tuple(sorted(ij))] for ij in pairs]
        boundary = ((a==x)|(b==x)) ^ ((a==y)|(b==y))
        h[np.arange(m),np.arange(m)] += .5+8*boundary
        h[dst,np.arange(m)] -= .5*sign
    assert np.array_equal(h,h.T)
    assert np.array_equal(2*h,np.rint(2*h))
    return states,index,h


def load_geometry(panel, surveyed):
    route = [tuple(x) for x in panel["ring_material_ports"]]
    stub = tuple(panel["opened_side_port"])
    n = len(route)
    links = [(i,(i+1)%n) for i in range(n)]
    links += [tuple((route+[stub]).index(tuple(x)) for x in r) for r in panel["restored_native_contacts"]]
    assert len(links) == n+1
    # Rotate the viewing chart so the source station is the radar receiver.
    stations = surveyed["ruler_audit"]["station_order"]
    first = stations.index(panel["birth"]["source_offset"])
    stations = stations[first:] + stations[:first]
    d = {frozenset(x["stations"]):x["echo_half_round_trip_ticks"]
         for x in surveyed["ruler_audit"]["pair_comparisons"]}
    m = len(stations)
    assert all(d[frozenset((stations[0],s))] == min(i,m-i) for i,s in enumerate(stations) if i)
    return n,route,stub,links,stations


def panel_experiment(panel, surveyed, rng):
    n,route,stub,links,stations = load_geometry(panel,surveyed)
    states,index,h = open_pair_operator(n,links)
    e,V = eigh(h)
    B = V[:,e<BOUND_CUT]
    assert B.shape[1] == n-1
    separation = [float(e[n-2]),float(e[n-1])]
    assert separation[0] < 18.01 < BOUND_CUT < 24.45 < separation[1]
    assert np.linalg.norm(h@V-V*e,np.inf)<5e-10
    assert np.linalg.norm(V.T@V-np.eye(len(e)),np.inf)<5e-10
    hc = h-BOUND_CUT*np.eye(len(h))
    unitary = {}
    def U(t):
        assert t>=0
        if t not in unitary:
            unitary[t] = (V*np.exp(-1j*t*(e-BOUND_CUT)))@V.T
        return unitary[t]

    # Calibrate the two first gateway heads before seeing any pair returns.
    m = len(stations)
    edge_bank = []
    mask = np.zeros((m,len(states)),dtype=bool)
    for j,s in enumerate(stations):
        internal = [tuple(sorted((a,b))) for a,b in links if b != n and route[a][0]==route[b][0]==s]
        assert len(internal)==2
        mask[j,[index[xy] for xy in internal]] = True
        r = min(j,m-j)
        bearing = ("local" if j==0 else "both" if j==m//2 else "+" if j<m//2 else "-")
        edge_bank.append({"opposite_head_bearing":bearing,"one_way_ticks":r})
    assert np.max(mask.sum(axis=0))==1
    depth = m//2
    # End of both interrogations on the observer clock, inclusive of the
    # latest return on the second pulse. Advance all branches to this time.
    final_epoch = LAG+2*depth
    none = m
    groups = [np.array([i for i,q in enumerate(edge_bank) if q["one_way_ticks"]==r])
              for r in range(depth+1)]
    rlist = [r["one_way_ticks"] for r in edge_bank]

    # Centre the free launch one gateway from the receiver. The +/- inputs
    # are complex conjugates with the same local occupation profile.
    aperture = np.array([index[tuple(sorted((i,(i+1)%n)))] for i in range(n)])
    origin = float(np.mean([i for i in range(n) if mask[1,aperture[i]]]))
    rel = (np.arange(n)-origin+n/2)%n-n/2
    def prepare(heading):
        v = np.zeros(len(e),complex)
        v[aperture] = np.exp(-rel**2/(2*1.6**2)+heading*1j*pi*rel/2)
        v /= np.linalg.norm(v)
        w = B@(B.T@v)
        admission = np.linalg.norm(w)**2
        return w/sqrt(admission),float(admission)

    def band_weight(v):
        return float(np.linalg.norm(B.T@v)**2)

    def make_probe(eta,pinned=False,blank=False):
        # First response of a tagged pulse. A yes branch keeps both stocks;
        # a no branch has the complementary amplitude on both visited heads.
        dt = np.eye(len(e)) if pinned else U(1)
        active = np.zeros_like(mask) if blank else mask
        def pulse(inp):
            out = [None]*(m+1)
            v = inp.copy()
            for r,ports in enumerate(groups):
                for j in ports:
                    out[j] = (r,sqrt(eta)*active[j]*v)
                v *= 1+(sqrt(1-eta)-1)*active[ports].any(axis=0)
                if r<depth:
                    v = dt@v
            out[none] = (depth,v)
            np.testing.assert_allclose(sum(np.linalg.norm(w)**2 for _,w in out),np.linalg.norm(inp)**2,atol=2e-11)
            return out
        return pulse

    results = []
    forward,aplus = prepare(1)
    back,aminus = prepare(-1)
    np.testing.assert_allclose(forward,back.conj(),atol=1e-12)
    np.testing.assert_allclose(U(LAG)@forward,
                               expm_multiply(-1j*LAG*csr_matrix(hc),forward),atol=2e-10)
    assert 0 < aplus <= 1+1e-12 and abs(aplus-aminus)<1e-12
    # Independent time reversal of both phase launch and read epoch.
    np.testing.assert_allclose((U(LAG)@back).conj(), U(LAG).conj()@forward, atol=1e-12)

    def compared(name,v,admission,eta,pinned=False,blank=False):
        pulse = make_probe(eta,pinned,blank)
        def go(t,w):
            return w if pinned else U(t)@w
        first = pulse(v)
        table = np.zeros((m+1,m+1,2))
        early = np.zeros((m+1,2))
        for i,(r,a) in enumerate(first):
            early[i] = (band_weight(a),max(0.,np.linalg.norm(a)**2-band_weight(a)))
            late = pulse(go(LAG-r,a))
            for j,(s,b) in enumerate(late):
                w = go(final_epoch-LAG-s,b)
                keep = band_weight(w)
                table[i,j] = (keep,max(0.,np.linalg.norm(w)**2-keep))
        single = np.zeros((m+1,2))
        for j,(r,a) in enumerate(pulse(go(LAG,v))):
            w = go(final_epoch-LAG-r,a)
            k = band_weight(w)
            single[j] = (k,max(0.,np.linalg.norm(w)**2-k))
        np.testing.assert_allclose([table.sum(),single.sum(),early.sum()],[1,1,1],atol=2e-10)
        np.testing.assert_allclose(table.sum(axis=(1,2)),early.sum(axis=1),atol=2e-10)
        # A separately rebuilt two-pulse law verifies the surface records:
        # time-ordered no-hit products and positive effects in Heisenberg form.
        if name == "plus" and eta==1:
            R = np.eye(len(e),dtype=complex)
            M = [None]*(m+1)
            for r,ports in enumerate(groups):
                at = U(r)@R
                for j in ports:
                    M[j] = U(r).conj().T@(mask[j,:,None]*at)
                R = R-U(r).conj().T@(mask[ports].any(axis=0)[:,None]*at)
            M[none] = R
            bank = np.asarray([A@v for A in M]).T
            for j,A in enumerate(M):
                predicted = np.sum(abs(A@U(LAG)@bank)**2,axis=0)
                np.testing.assert_allclose(predicted,table[:,j].sum(axis=1),atol=2e-10)
        # All acquisition banks include misses. One bank tracks the first
        # echo and separately interrogates its surviving band, so it does not
        # insert that band measurement between the pulses in the joint bank.
        def counts(p):
            return rng.multinomial(SHOTS,p.ravel()/p.sum()).reshape(p.shape)
        joint,early_audit,late_only = map(counts,(table,early,single))
        first_old = joint[:m,:m].sum(axis=2)
        found = int(first_old.sum())
        different = int(found-np.trace(first_old))
        range_diff = np.asarray(rlist)[None,:]-np.asarray(rlist)[:,None]
        two = joint[:m,:m,:]
        if blank:
            assert found == 0 and joint[none,none].sum()==SHOTS
        if pinned and eta==1:
            assert different==0
        return {
            "preparation":name,"band_prepare_admission":admission,"local_echo_efficiency":eta,
            "first_and_second_echo_by_terminal_in_band_then_outside_counts":joint.tolist(),
            "first_echo_and_early_band_check_counts":early_audit.tolist(),
            "late_only_echo_by_terminal_band_counts":late_only.tolist(),
            "two_returns":found,"two_returns_different_gateway_receipt":different,
            "two_returns_different_range":int(two[range_diff!=0].sum()),
            "two_returns_ending_in_band":int(two[:,:,0].sum()),
            "two_return_range_decrease_then_increase": [int(two[range_diff<0].sum()),int(two[range_diff>0].sum())],
            "late_readout_total_variation_with_or_without_first_probe_all_starts":float(
                np.abs(joint.sum(axis=(0,2))-late_only.sum(axis=1)).sum()/(2*SHOTS)),
        }

    for eta in POINTER_STRENGTH:
        results.extend([compared("plus",forward,aplus,eta),compared("minus",back,aminus,eta),
                        compared("pinned",forward,aplus,eta,pinned=True)])
    results.append(compared("blank_probe",forward,aplus,1.,blank=True))
    return {"birth":panel["birth"], "ring_ports":n,"open_stub":stub,"radar_receiver":stations[0],
            "oriented_calibration_gateway_stations": [stations[1],stations[-1]],
            "open_band_order":int(B.shape[1]),"highest_in_and_lowest_out_band_exchange_energies":separation,
            "probe_launches":[0,LAG],"terminal_band_check_after_tick":final_epoch,
            "echo_dictionary":[dict(q,return_delay=2*q["one_way_ticks"]) for q in edge_bank]+[{"no_echo":True}],
            "station_mounts_for_replay_not_available_as_detector_labels":stations,
            "cohorts":results}


def run():
    raw,survey = BASE.read_bytes(),SURVEY.read_bytes()
    bookings = json.loads(survey)
    assert bookings["collision_input_sha256"] == sha256(raw).hexdigest()
    rng = np.random.default_rng(202612031214)
    return {
        "scope": "Simulated observer receipts in an added instrument on two registered Level 13 ring charts with one fixed native side seam open. No native beam-to-pair or proper-time claim.",
        "shots_per_bank":SHOTS,"band_boundary_exchange_energy":BOUND_CUT,
        "collision_fixture_sha256":sha256(raw).hexdigest(),"echo_calibration_sha256":sha256(survey).hexdigest(),
        "panels":[panel_experiment(p,q,rng)
                  for p,q in zip(json.loads(raw)["panels"],bookings["cohorts"],strict=True)],
    }


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify",action="store_true")
    verify=ap.parse_args().verify
    body=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if verify:
        assert body==OUT.read_text()
        print("Verified two-pulse clocks, tag receipts, open-band readouts and disturbance controls.")
    else:
        OUT.write_text(body)
