"""Test local time and vacuum energy attachments on the same tagged chamber."""

import argparse
import json
from itertools import product
from math import asin, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ...row_01.fragmentation.measure import LAW, hash_file
from ...row_02.reservoir_phase import decode, path_embedding, read_law, reference_word, source
from ...row_01.regional_moments import calibrated_turns
from ...row_30.cross_level import level202_rows
from .measure import GAIN, GAP, rail_unitary, work_control

HERE = Path(__file__).resolve().parent
OUT = HERE / "attachments.json"
SHOTS, SEED = 1 << 24, 2026120321
GAPS = (GAP,(5+sqrt(5))/2)
# Held changes of asymmetry using the same local tag booking. The phase
# comparison never consumes these programmed durations as its measurement.
WAITS = ((.29,.29),(.51,.29),(.29,.51),(.48,.34))
ZERO = (.19,.32)


def archive(material, home, peer):
    suffix = "runs/level202-r3000/level202-central.json"
    manifest = next(p for p in (LAW/suffix,LAW/"v3"/suffix) if p.is_file())
    digest=hash_file(manifest)
    assert digest=="7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"
    receipt = json.loads(manifest.read_text())
    read = level202_rows(material,receipt)
    subset = {}
    def neighbors(k):
        k = int(k)
        if str(k) not in subset:
            near,row = read(np.uint64(k))
            subset[str(k)] = {"peers":list(near),"enrollment":int(row[7]),"primary_bytes":row[4:7].tolist()}
        return subset[str(k)]["peers"]
    for a in (home,peer):
        for b in neighbors(a):
            assert a in neighbors(b)
    files=("keys.u64","rows.u8","neighbors.u32","core-mask.u8")
    return {"receipt_sha256":digest,"table_digests":{f:receipt["inputs_sha256"][f] for f in files},
            "compared_rows":subset}


def echo_geometry(archive, stations):
    rows = archive["compared_rows"]
    def enrolled(a,b):
        l,r = (rows[str(v)] for v in (a,b))
        i,j = l["peers"].index(b),r["peers"].index(a)
        assert (l["enrollment"]>>i & 1)==(r["enrollment"]>>j & 1)==1
        p,q = l["primary_bytes"][i],r["primary_bytes"][j]
        assert q==(p&240)|((p&3)<<2)|((p>>2)&3)
    def relay(path):
        owner=path[0]
        events=[(owner,0,"launch")]
        for route,kind in ((path,"request"),(path[::-1],"echo")):
            for peer in route[1:]:
                enrolled(owner,peer)
                events.append((peer,events[-1][1]+1,kind))
                owner=peer
            if kind=="request":
                events.append((owner,events[-1][1]+1,"turnaround"))
        assert events[-1][0]==path[0] and events[-1][2]=="echo"
        return events
    report = {}
    for center in stations:
        ns=rows[str(center)]["peers"]
        assert len(ns)==3 and len(set(ns))==3
        for b in ns:
            enrolled(center,b)
        # Emit request and echo on the certified star. An adjacent pair
        # would defeat the exclusion of a one-hop substitute route.
        assert all(a not in rows[str(b)]["peers"] for a in ns for b in ns if a!=b)
        # Unit turnaround measured by the relay itself. The hop reader
        # for these active trials carries a copy of the predecessor rank.
        one_hop = [relay((center,b)) for b in ns]
        two_hop = [relay((a,center,b)) for i,a in enumerate(ns) for b in ns[i+1:]]
        one_hop_ages = [e[-1][1] for e in one_hop]
        two_hop_ages = [e[-1][1] for e in two_hop]
        turnaround = 1
        radii = [(t-turnaround)//2 for t in one_hop_ages]
        pair_distances = [(t-turnaround)//2 for t in two_hop_ages]
        # Euclidean identity: sum_{i<j}|x_i-x_j|^2 =
        # 3 sum_i|x_i|^2 - |sum_i x_i|^2. Applies in every spatial dim.
        slack = 3*sum(s*s for s in radii)-sum(s*s for s in pair_distances)
        assert slack==-3
        report[str(center)] = {"neighbors":ns,"gateway_light_tick_foil":{
            "one_hop_roundtrips":one_hop_ages,"neighbor_pair_roundtrips":two_hop_ages,
            "request_and_echo_event_records":one_hop+two_hop,
            "turnaround":turnaround,"flat_stationary_radar_geometry_slack":slack,
        }}
    return report


def hand_chip():
    H=np.zeros((12,12))
    for a,b in CELL_SEAMS:
        H[a,a]+=.5
        H[b,b]+=.5
        H[a,b]-=.5
        H[b,a]-=.5
    values,modes=eigh(H)
    uniform = np.ones(12)/sqrt(12)
    assert np.linalg.norm(H@uniform)<1e-14
    preparations = []
    for g in GAPS:
        V=modes[:,abs(values-g)<1e-12]
        bright=V@V[0,:]
        bright/=np.linalg.norm(bright)
        preparations.append(np.column_stack(((uniform+bright)/sqrt(2),(uniform+1j*bright)/sqrt(2))))
    return H,preparations


def hand_read(rng, chip, base, t, epsilon):
    H,V=chip
    probabilities = [np.abs((expm(-1j*u*H)@v)[0])**2
                     for u,v in product((base,base+t),V)]
    counts = np.asarray(rng.binomial(SHOTS,np.stack(probabilities))).reshape(2,2,2)
    normalized = counts/SHOTS-1/6
    angles = np.arctan2(normalized[:,:,1],normalized[:,:,0])
    decode = (angles[1]-angles[0])/np.asarray(GAPS)
    errors = 2*asin(sqrt(2)*epsilon/GAIN)/np.asarray(GAPS)
    assert np.all(abs(decode-t)<errors)
    assert abs(decode[0]-decode[1])<sum(errors)
    return {"start_end_by_slow_fast_mode_then_cosine_sine_clicks":counts.tolist(),
            "elapsed_by_mode":decode.tolist(),"simultaneous_halfwidths":errors.tolist()}


def chamber_energy(rng,epsilon):
    # Separate banks read squared load contrast and odd exchange parity,
    # using a sharp local two-port charge measurement and swap test.
    E = np.eye(3)
    swap = E[[0,2,1]]
    d_squared = np.diag([0,1,1])
    odd = (E-swap)/2
    outcomes = {}
    modes={"blank":np.array([1,0,0]),
           "even":np.array([0,1,1])/sqrt(2),
           "odd":np.array([0,1,-1])/sqrt(2)}
    N = np.diag([0,1,1])
    for k,mode in modes.items():
        mode=mode.reshape(3,1)
        contrasts = float((mode.T@d_squared@mode)[0,0])
        parity = float((mode.T@odd@mode)[0,0])
        expected = dict(blank=0,even=8,odd=9)[k]
        assert abs(KAPPA*contrasts+parity-expected)<1e-13
        a,b = rng.binomial(SHOTS,np.clip([contrasts,parity],0,1))
        estimated = (KAPPA*int(a)+int(b))/SHOTS
        outcomes[k]={"contrast_positive_count":int(a),"swap_odd_count":int(b),
                     "observed_energy_relative_to_evacuated_rail":estimated,
                     "simultaneous_energy_halfwidth":(KAPPA+1)*epsilon,
                     "probability_current_zero":True}
        # Fixed-local-load terminal orientation: in either holding mode
        # the two sharp port distributions agree across repeated reads.
        for t in (.21,.83,1.9):
            evolved=expm(-1j*t*(KAPPA*d_squared+odd))@mode
            np.testing.assert_allclose(abs(evolved)**2,mode**2,atol=1e-14)
            assert abs(np.imag(evolved[1,0].conjugate()*evolved[2,0]))<1e-14
            # Changing the energy dictionary adds a load term, including
            # the transferred stock when it occupies a reference rail.
            for shift in (4,7):
                compare=expm(-1j*t*(KAPPA*d_squared+odd+shift*N))@mode
                np.testing.assert_allclose(compare@compare.conj().T,evolved@evolved.conj().T,atol=1e-14)
    return outcomes


def vacuum_work_control(rng, epsilon):
    """Scan a battery gap with the original tag caught in a separate store."""
    coupling=1/96
    dwell=pi/(2*coupling)
    trials={}
    for mode,rail_energy in (("even",KAPPA),("odd",KAPPA+1)):
        readings=[]
        for gap in range(1,13):
            # One block for each weak component. The stored stock carries
            # the same load and charge as the released stock. The contact
            # acts as identity on the weak code, even with its partner.
            H=np.array([[rail_energy,coupling],[coupling,gap]])
            wave=expm(-1j*dwell*H)[:,0]
            rabi=sqrt(coupling**2+((rail_energy-gap)/2)**2)
            expected=(coupling/rabi*np.sin(rabi*dwell))**2
            np.testing.assert_allclose(abs(wave[1])**2,expected,rtol=0,atol=1e-12)
            for shift in (4,7):
                shifted=expm(-1j*dwell*(H+shift*np.eye(2)))[:,0]
                np.testing.assert_allclose(abs(shifted)**2,abs(wave)**2,rtol=0,atol=1e-12)
            interaction=2*coupling*np.real(wave[0].conjugate()*wave[1])
            switch_work=-interaction
            assert abs(rail_energy-(rail_energy*abs(wave[0])**2+gap*abs(wave[1])**2-switch_work))<1e-10
            hits=int(rng.binomial(SHOTS,np.clip(abs(wave[1])**2,0,1)))
            assert abs(hits/SHOTS-expected)<epsilon
            readings.append({"battery_gap":gap,"store_and_battery_up":hits,
                             "rail_and_battery_down":SHOTS-hits,
                             "exact_mean_switch_work":round(float(switch_work),12)})
        selected=max(readings,key=lambda x:x["store_and_battery_up"])
        assert selected["battery_gap"]==rail_energy and selected["store_and_battery_up"]==SHOTS
        assert all(x["store_and_battery_up"]/SHOTS<.001 for x in readings if x is not selected)
        trials[mode]={"winning_gap_from_new_counts":selected["battery_gap"],"gap_scan":readings}
    return {"coupling":coupling,"dwell_in_booked_exposure":dwell,
            "empty_input_has_no_active_transfer_block":True,"mode_and_battery_records":trials}


def fringe(rng, bounds):
    addresses,heralds = source()
    W=path_embedding()
    plate,word=reference_word(calibrated_turns()[0][::2])
    receipt=[]
    chip=hand_chip()
    eps=bounds
    for mode in ("even","odd"):
        rows=[]
        for a,b in WAITS:
            ha,hb=(hand_read(rng,chip,bias,t,eps) for bias,t in zip(ZERO,(a,b),strict=True))
            a_fast,b_fast=(h["elapsed_by_mode"][1] for h in (ha,hb))
            da,db=(h["simultaneous_halfwidths"][1] for h in (ha,hb))
            u,v=rail_unitary(a,mode),rail_unitary(b,mode)
            law=read_law(W,heralds,u,v,plate)
            p=np.clip(law[2],0,1)
            counts=[rng.multinomial(SHOTS,x.ravel()).reshape(3,2) for x in p]
            quorum=[2*x[:,1].sum()/SHOTS-1 for x in counts]
            exact=decode(law)[0,0]
            assert abs(complex(*quorum)-exact)<2*sqrt(2)*eps
            # Coherent clocking on both alternatives leaves the common lab
            # phase unobservable under the same uniform total-load offset.
            for shift in (4,7):
                common=np.exp(-1j*shift*.95)
                shifted=read_law(W,heralds,common*u,common*v,plate)
                np.testing.assert_allclose(shifted,law,atol=1e-13,rtol=0)
            row={"fast_clock_difference":a_fast-b_fast,"independent_hand_records":[ha,hb],
                 "original_partner_Z_by_reunion_counts_for_both_quadratures":[x.tolist() for x in counts],
                 "phase_estimate":atan2(quorum[1],quorum[0])}
            if a!=b:
                dt=a_fast-b_fast
                phase=np.sign(dt)*row["phase_estimate"]
                angle=asin(2*sqrt(2)*eps)
                err=da+db
                assert abs(dt)>err
                interval=[(phase-angle)/(abs(dt)+err),(phase+angle)/(abs(dt)-err)]
                assert interval[0]<KAPPA+(mode=="odd")<interval[1]
                row["rate_from_fast_independent_clock"]=interval
            rows.append(row)
        receipt.append({"mode":mode,"records":rows})
    return {"source_vacancy_partner":addresses,"peer_relative_calibration_word":word,"comparisons":receipt}


def run(raw):
    addresses,_=source()
    assert addresses==(1597149965,1597149962,1597149967)
    rng=np.random.default_rng(SEED)
    epsilon=sqrt(log(2*300/.01)/(2*SHOTS))
    results=fringe(rng,epsilon)
    chamber=chamber_energy(rng,epsilon)
    for arm in results["comparisons"]:
        key=arm["mode"]
        lo,hi=arm["records"][1]["rate_from_fast_independent_clock"]
        assert lo<chamber[key]["observed_energy_relative_to_evacuated_rail"]<hi
    unload=vacuum_work_control(rng,epsilon)
    for key,read in unload["mode_and_battery_records"].items():
        assert read["winning_gap_from_new_counts"]==chamber[key]["observed_energy_relative_to_evacuated_rail"]
    return {"scope":"Same authenticated Level 202 strict birth and local aperture. Separate mode-clock and chamber "
                    "energy banks. The native wiring supplies the relay test; its hop cadence is a foil, "
                    "not a calibrated optical channel.",
            "archive":raw,"local_clock_gaps_rad_per_booked_exposure":GAPS,"reference_hand_start_programs":ZERO,
            "simultaneous_99pct_bernoulli_error_bound":epsilon,"shots_per_setting":SHOTS,"seed":SEED,
            "fringe_and_two_clock_checks":results,"relay_geometry_control":echo_geometry(raw,addresses[:2]),
            "chamber_readouts":chamber,"work_check":work_control(),"rail_to_parked_store_work":unload,
            "same_records_rest_offset_examples":{"offsets":[0,4,7],"even_rail_energy_above_blank":[8,12,15],
                                                 "odd_rail_energy_above_blank":[9,13,16]},
            "identified_proper_time":None,"identified_physical_rest_energy_above_vacuum":None}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--material",type=Path)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    assert args.material or not args.write
    raw=archive(args.material,1597149965,1597149962) if args.material else json.loads(OUT.read_text())["archive"]
    data=json.dumps(run(raw),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(data)
    else:
        assert OUT.read_text()==data,"Stored attachment audit differs"
    print("Local-clock and chamber attachment audit checked")
