"""Weigh a tagged stock by force and a clock, then test a held balancing force."""

import argparse
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import ndtr

from .impulse_shell_bench import meter_calibration, shell_bounds
from .matched_tag_observables import operator, phase_energy
from .released_pair_echo import BASE


OUT = Path(__file__).with_name("observer-weighing-suite.json")
SHOTS = 1 << 29
DT = .125
T = 4.
TRAINING_DRIVE = .06
HELD_DRIVES = (.12,.28)
ACCELERATION_MARKS = (.05,.19)
READING_TOLERANCE = .00015


def extrema(x):
    return [x[0],x[-1]]


def measure_centroid(positions, weights, rng):
    counts=rng.multinomial(SHOTS,weights/weights.sum())
    radius=(positions[-1]-positions[0])*sqrt(log(2*8192/.01)/(2*SHOTS))
    mean=float(positions@counts/SHOTS)
    assert abs(mean-positions@weights)<=radius+1e-12
    return {"position_counts":counts.tolist(),"centroid_interval":[mean-radius,mean,mean+radius]}


def combine(a,b,unit=1.):
    return [(a[0]-b[2])/unit,(a[1]-b[1])/unit,(a[2]-b[0])/unit]


def ratio(a,b):
    assert b[0]>0
    lo,hi=shell_bounds([extrema(a),extrema(b)],lambda x,y:x/y)
    return [lo,a[1]/b[1],hi]


def overlaps(a,b,padding=0.):
    return bool(a[0]<=b[-1]+padding and b[0]<=a[-1]+padding)


def run_bench(kind,n,read_impulse,rng,panel=None,k0=0.):
    continuum=kind=="supplied_continuum_control"
    marker_positions=np.arange(-64,65)/8
    marker_edges=np.r_[-np.inf,(marker_positions[:-1]+marker_positions[1:])/2,np.inf]
    colour_idle=None
    if continuum:
        # Exact free Gaussian time-of-flight, read with a finite bin camera.
        # Integral of the Gaussian over each camera bin is independently
        # computed, including the two overflow pixels.
        positions=np.arange(-160,161)/8
        edges=np.r_[-np.inf,(positions[:-1]+positions[1:])/2,np.inf]
        reference_inertia=1.6

        def acquire(force,t):
            mean=force*t*t/(2*reference_inertia)
            sigma=sqrt(1.1**2+(t/(2*1.1*reference_inertia))**2)
            rec=measure_centroid(positions,np.diff(ndtr((edges-mean)/sigma)),rng)
            # Independent continuous-clock reference, not used to train force.
            return {**rec,"edge_pixel_counts":sum(rec["position_counts"][j] for j in (0,-1))}
    else:
        positions=np.arange(n)-n//2
        # Open the closing link well away from the launch. The finite bench
        # retains the exact native path swaps and 8-unit load contrast.
        path=[(j,j+1) for j in range(n-1)]
        h,_=operator([(j,) for j in range(n)],path)
        eig,V=eigh(h)
        initial=np.where(abs(positions)<=3,np.exp(-positions**2/(2*1.8**2)+1j*k0*positions),0.)
        initial/=np.linalg.norm(initial)
        half=expm(-.5j*DT*h)
        colour_idle=phase_energy(np.array([0.]),np.array([1.]),rng)

        def acquire(force,t):
            v=initial.copy()
            drive=np.exp(1j*force*DT*positions)
            for _ in range(round(t/DT)):
                v=half@(drive*(half@v))
            np.testing.assert_allclose(np.linalg.norm(v),1,atol=1e-10)
            rec=measure_centroid(positions,abs(v)**2,rng)
            energy=phase_energy(eig,abs(V.T@v)**2,rng)
            return {**rec,"edge_pixel_counts":sum(rec["position_counts"][j] for j in (0,-1)),
                    "independent_energy_meter_with_isolated_colour_reference":energy}

    def one(drive,t):
        # The kick repeats at a fixed cadence on the stock and with opposite
        # sign on a second pointer. That actuator is read on a separate,
        # previously calibrated free rail after all kicks have ended.
        recoil=read_impulse(-drive*t)
        r=recoil["impulse_interval_on_reference"]
        force=[-r[2]/t,-r[1]/t,-r[0]/t]
        return {**acquire(drive,t),"actuator_recoil":recoil,"force_interval_from_actuator":force}

    def signed_pair(f,t):
        a,b=one(f,t),one(-f,t)
        force=combine(a["force_interval_from_actuator"],b["force_interval_from_actuator"],2)
        acceleration=combine(a["centroid_interval"],b["centroid_interval"],t*t)
        return {"duration":t,"force_from_opposed_recoils":force,"observed_odd_acceleration":acceleration,
                "positive_and_negative_acquisitions":[a,b]}

    at_rest=acquire(0.,0.)
    zero=[one(0.,t) for t in (T/2,T)]
    fit=signed_pair(TRAINING_DRIVE,T)
    m=ratio(fit["force_from_opposed_recoils"],fit["observed_odd_acceleration"])
    held=[]
    for f,t in ((TRAINING_DRIVE,T/2),*((f,T) for f in HELD_DRIVES)):
        row=signed_pair(f,t)
        expected=ratio(row["force_from_opposed_recoils"],m)
        row.update({"predicted_odd_acceleration":expected,"matches":overlaps(expected,row["observed_odd_acceleration"])})
        held.append(row)

    # Weighing: use the small-force calibration to book a *new* force
    # before opening the position counts at a held carriage acceleration.
    carried=[]
    for a in ACCELERATION_MARKS:
        aim=float(m[1]*a)
        comparisons=[]
        for t in (T/2,T):
            signal=signed_pair(aim,t)
            marker=[measure_centroid(marker_positions,np.diff(ndtr((marker_edges-g*t*t/2)/.26)),rng)
                    for g in (a,-a)]
            carriage=combine(marker[0]["centroid_interval"],marker[1]["centroid_interval"],t*t)
            base=combine(signal["observed_odd_acceleration"],carriage)
            comparisons.append({"tag_signed_receipts":signal,"independent_carriage_camera_reads":marker,
                                "measured_odd_carriage_acceleration":carriage,
                                "relative_residual_in_acceleration":base,
                                "balances":overlaps(base,[0,0],READING_TOLERANCE)})
        carried.append({"held_carriage_acceleration":a,"booked_drive_after_training":aim,
                        "comparison_at_two_times":comparisons,
                        "balances":all(c["balances"] for c in comparisons)})
    return {"apparatus":kind,"phase_gradient_at_preparation":k0,
            "registered_one_stock_native_path_in_order":panel["ring_material_ports"] if panel else None,
            "position_bin_coordinates_in_supplied_rail_units":positions.tolist(),
            "carriage_marker_bin_coordinates_in_same_units":marker_positions.tolist(),
            "fixed_reference_inertia_in_benchmark_only":reference_inertia if continuum else None,
            "isolated_colour_only_phase_reference":colour_idle,
            "start_no_drive_reading":at_rest,"undriven_at_two_later_times":zero,
            "training_reads":fit,"fitted_force_over_acceleration":m,"held_force_and_duration_predictions":held,
            "held_balance_test":carried}


def run():
    raw=BASE.read_bytes()
    archive=json.loads(raw)
    rng=np.random.default_rng(202612032127)
    read,cal=meter_calibration(rng)
    control=run_bench("supplied_continuum_control",0,read,rng)
    assert overlaps(control["fitted_force_over_acceleration"],[1.6,1.6])
    assert all(x["matches"] for x in control["held_force_and_duration_predictions"])
    assert all(x["balances"] for x in control["held_balance_test"])
    findings=[]
    for p in archive["panels"]:
        n=len(p["ring_material_ports"])
        arm0=run_bench("tagged_weak_stock",n,read,rng,p,0.)
        arm1=run_bench("same_tag_nonzero_initial_phase_gradient",n,read,rng,p,pi/3)
        assert not overlaps(arm0["fitted_force_over_acceleration"],arm1["fitted_force_over_acceleration"])
        findings.append({"source":p["birth"],"rails":n,"zero_and_nonzero_phase_benches":[arm0,arm1]})
    return {"scope":"Simulated observer weighings on fixed Level 13 paths and a known continuum control. Rail rulers, force coupler, clock and reference are supplied. No gravitational weight or bulk proper momentum is inferred.",
            "guide_booking_sha256":sha256(raw).hexdigest(),"position_shots_per_bank":SHOTS,
            "force_cadence":DT,"nominal_exposure":T,"actuator_calibration":cal,
            "training_drive_magnitude":TRAINING_DRIVE,
            "balance_acceleration_tolerance_beyond_count_intervals":READING_TOLERANCE,
            "continuum_control":control,"panels":findings}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    check=parser.parse_args().verify
    result=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if check:
        assert result==OUT.read_text()
        print("Verified observer clocks, reference force, held balance tests and independent energy comparisons.")
    else:
        OUT.write_text(result)
