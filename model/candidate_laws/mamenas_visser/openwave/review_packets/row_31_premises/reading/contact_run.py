"""Regenerate the source-contact spectrometer records, including all outcome classes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from .instrument import (central_spin, make_layers, mode_records, native_turn, number,
                         pair, poles, radial_path, template, terminal, transfer)

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (312311, 312389)
WAITS = (0, 1, 2, 3)
# Two labs, four boards, both clocks, all reported held scalar tests.
WIDTH = math.sqrt(2*math.log(2*2048/.01)/SHOTS)


def sample(probabilities, rng):
    p = np.maximum(0., np.array(probabilities,dtype=float))
    assert abs(sum(p)-1)<1e-8
    return rng.multinomial(SHOTS,p/sum(p)).tolist()


def polarized_calibration(z, rng):
    data = {}
    for name, x in (("X",z.real),("Y",z.imag)):
        data[name] = sample([(1+x)/2,(1-x)/2],rng)
    observed = complex(*[(data[name][0]-data[name][1])/SHOTS for name in ("X","Y")])
    # The true unit vector lies in this confidence rectangle. Enclose its angle
    # by the tangent from zero to the rectangle's circumscribed disk.
    error = math.asin(min(1.,math.sqrt(2)*WIDTH/abs(observed)))
    angle = np.angle(observed)
    data["angle_interval"]=[number(angle-error),number(angle+error)]
    return data,observed/abs(observed)


def angular_interval(counts):
    z=complex(*[(counts[name][0]-counts[name][1])/SHOTS for name in ("X","Y")])
    if abs(z)<=math.sqrt(2)*WIDTH:
        return None
    e=math.asin(math.sqrt(2)*WIDTH/abs(z))
    return [number(np.angle(z)-e),number(np.angle(z)+e)]


def spatial_fringe(wave, first, second, rng):
    p,q=wave[first],wave[second]
    total=abs(p)**2+abs(q)**2
    return {name:sample([(total+v)/2,(total-v)/2,1-total],rng)
            for name,v in (("X",2*(p.conjugate()*q).real),("Y",2*(p.conjugate()*q).imag))}


def laboratory(seed, paths, remove_central_turn=False):
    rng=np.random.default_rng(seed)
    # Pure equal-sector like standards always give +. Crossed core/pilot are
    # orthogonal. A false declaration of these marginals changes the booking.
    source_cross=sample([.5,.5],rng)
    ab=(source_cross[0]-source_cross[1])/SHOTS
    s=math.sqrt(float(np.clip(2-2*ab,0,2)))
    edge=paths["1"][:2]
    z,_,_=central_spin(edge,s)
    cal,observed=polarized_calibration(z,rng)
    lo,hi=cal["angle_interval"]
    def ray_result(phi):
        g=np.exp(1j*phi)
        return g*g/(2*g-1)
    ends=[ray_result(phi) for phi in (lo,hi)]
    _,b0,w0=central_spin(edge,math.sqrt(2))
    active,_=native_turn(edge,s)
    fixed_leak=[number(1-abs(np.vdot(v,active[:3,:3]@v))**2) for v in (b0,w0)]
    rec={"source_AA":[SHOTS,0],"pilot_BB":[SHOTS,0],"source_AB":source_cross,
         "source_removed_AB":[SHOTS,0],"setting":number(s),"spin_return":cal,
         "nominal_axes_at_actual_turn_leakage_blank_mark":fixed_leak,
         "propagated_ray_pole_99":{"radius":sorted(number(abs(v)) for v in ends),
                                  "phase":sorted(number(np.angle(v)) for v in ends)},
         "parked_phase_at_first_and_next_radius":[pair(z),pair(1)],
         "parked_next_radius_clock":polarized_calibration(1+0j,rng)[0],"boards":{}}
    for cells,path in paths.items():
        n=len(path)-1
        contacts,_=make_layers(n)
        actual,_,_=central_spin(path[:2],s)
        if remove_central_turn:
            actual = 1.
        launch=template(n,observed)
        impulse=np.eye(n,dtype=complex)[:,0]
        banks={}
        for name, v in (("local_impulse",impulse),("calibrated_envelope",launch)):
            records={}
            for wait in WAITS:
                theory,w=terminal(v,v,actual,contacts,wait)
                counts={k:sample(theory[k],rng) for k in ("X","Y")}
                pos=sample([*theory["positions_per_mark_start"],*theory["first_minus_mark_arm"]],rng)
                entry={"theory":theory,"path_counts_plus_minus_other_first_refusal":counts,
                       "terminal_address_then_first_refusal_counts":pos,"clock_phase_interval":angular_interval(counts)}
                if wait in (0,1,3):
                    entry["first_dimer_spatial_phase_counts"]=spatial_fringe(w,1,2,rng)
                    entry["root_and_neighbor_spatial_phase_counts"]=spatial_fringe(w,0,1,rng)
                records[str(wait)]=entry
            banks[name]=records
        finite=mode_records(n,actual)
        vals=np.array([item["phase"] for item in finite["active_poles"]])
        deepest=min(vals)
        rec["boards"][cells]={"sharp":finite,"records":banks,
            "held_phase_test":{"deepest":number(deepest),
                "targets_and_nearest_pole_separations":{str(j):[number(deepest/j**2),number(np.min(abs(vals-deepest/j**2)))] for j in (2,3)}}}
    return rec


def controls(paths):
    out={}
    for cells,path in paths.items():
        n=len(path)-1
        z,_,_=central_spin(path[:2],math.sqrt(2))
        raw=(1+z)/2
        impulse=np.eye(n,dtype=complex)[:,0]
        contacts,_=make_layers(n)
        removed,_=terminal(impulse,impulse,1.,contacts,1)
        # Fresh host stocks are independent exact blanks: all host signs are
        # positive and untouched delivery has no spatial motion.
        out[cells]={"raw_cross":mode_records(n,raw),
                    "source_removed_poles":[number(np.angle(v)) for v in poles(n,1.)[0]],
                    "removed_impulse":removed,"fresh_host_impulse_phase":number(np.angle(z)),
                    "fresh_host_terminal_addresses":([1]+[0]*(n-1))}
    return out


def run(remove_central_turn=False):
    boards={"1":carrier.cell(),**{str(20*4**i):carrier.federation(i) for i in range(3)}}
    paths={k:radial_path(v) for k,v in boards.items()}
    for route in paths.values():
        for a,b in zip(route[1:],route[2:]):
            _,ops=native_turn((a,b),0)
            np.testing.assert_allclose(ops[0][:3,:3],np.eye(3),atol=1e-14)
    out={"candidate_sha256":hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
         "seeds":list(SEEDS),"shots_per_bank":SHOTS,"simultaneous_99pct_signed_mean_halfwidth":number(WIDTH),
         "paths":paths,"labs":{str(s):laboratory(s,paths,remove_central_turn) for s in SEEDS},"controls":controls(paths)}
    for trial in out["labs"].values():
        measured = trial["boards"]["320"]["records"]["calibrated_envelope"]["1"]["clock_phase_interval"]
        if measured is None or measured[1] >= -.30:
            raise ValueError("the spatially localized clock failed to resolve the negative central-source phase")
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--mutate",action="store_true",help="park the actual central drive after calibration; test the same signed-return gate")
    args=parser.parse_args()
    target=HERE/"results.json"
    try:
        records=run(args.mutate)
    except ValueError as error:
        raise SystemExit(str(error)) from error
    contents=json.dumps(records,indent=2,ensure_ascii=False)+"\n"
    if args.write:
        target.write_text(contents)
    elif not target.exists() or target.read_text()!=contents:
        raise SystemExit("central probe records differ")
    else:
        print("All central-source paths, material clocks, counts and controls reproduced.")

