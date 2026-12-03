"""Two-view quantum position/velocity benchmark with a held late receiver."""

import argparse
import json
from math import cos, erf, pi, sin, sqrt
from pathlib import Path

import numpy as np


OUT = Path(__file__).with_name("observer-motion-suite.json")
N = 1 << 17
TA, TB = 2.4, 4.05
TIMES = np.array([0., .85, 1.70])
MASS = 2.5
SIGX = np.array([.60, .70, .50])
SIGV = 1 / (2 * MASS * SIGX)
SA, SB, SV = .30, .22, .08
CLOCK_AFFINE = (-.272, 1.031)
ORIGIN = np.array([.41, -.26, .37])
DRIFT = np.array([-.11, .065, .04])
V_BIAS = np.array([.031, -.026, .045])
V_GAIN = np.array([1.12, .96, 1.07])
I = np.eye(3)


def rotation(a,b):
    return np.array([[cos(a),-sin(a),0.],[sin(a),cos(a),0.],[0.,0.,1.]]) @ np.array([
        [cos(b),0.,sin(b)],[0.,1.,0.],[-sin(b),0.,cos(b)]])


ROT = rotation(33*pi/180,25*pi/180)


def stats(x):
    return {"mean":x.mean(axis=0).tolist(), "covariance":np.cov(x.T).tolist(), "count":len(x)}


def quantum_check():
    """Independent scalar Fourier propagation of a conditionally measured wave."""
    a, v, sig = .60,.23,.50
    size,L = 1 << 14,80.
    x = (np.arange(size)-size//2)*L/size
    k = 2*pi*np.fft.fftfreq(size,d=L/size)
    initial = np.exp(-((x-a)/(2*sig))**2+1j*MASS*v*x)
    initial /= np.linalg.norm(initial)
    def free(state,t):
        return np.fft.ifft(np.fft.fft(state)*np.exp(-.5j*t*k*k/MASS))
    # Only this check chooses a particular continuous pointer outcome.
    z = 1.57
    state = free(initial,TA)*np.exp(-((x-z)/(2*SA))**2)
    state /= np.linalg.norm(state)
    density = abs(free(state,TB-TA))**2
    observed_mean = float(x@density)
    observed_var = float(((x-observed_mean)**2)@density)
    sx2,sv2,noise = sig**2,1/(4*MASS**2*sig**2),1/(4*MASS**2*SA**2)
    aa,ba = sx2+TA**2*sv2+SA**2,sx2+TA*TB*sv2
    expect_mean = a+TB*v+ba/aa*(z-a-TA*v)
    expect_var = sx2+TB**2*sv2+(TB-TA)**2*noise-ba**2/aa
    np.testing.assert_allclose([observed_mean,observed_var],[expect_mean,expect_var],atol=1e-10,rtol=0.)
    return {"axis_pure_state_pointer_outcome":z,"later_mean":observed_mean,
            "later_variance_before_final_detector":observed_var,"fft_grid_points":size}


def room(rng):
    """Calibrate positions, velocity analyzer and clocks with no particle trials."""
    def B_loc(x,t):
        return (x-ORIGIN-DRIFT*t)@ROT.T
    def clock(t):
        return CLOCK_AFFINE[0]+CLOCK_AFFINE[1]*t
    def normal(mu,sigma):
        return rng.normal(mu,sigma,size=(N,3))
    lights=[]
    for x,t in [(np.zeros(3),0.),(I[0]*2,0.),(I[1]*2,0.),(I[2]*2,0.),
                (np.zeros(3),1.6),(np.zeros(3),3.2)]:
        lights.append({"certified_lamp":x.tolist(),"A_tick":t,"B_tick":clock(t),
                       "A_read":stats(normal(x,SA)),"B_read":stats(normal(B_loc(x,t),SB))})
    X = np.array([r["certified_lamp"]+[1.,r["A_tick"]] for r in lights])
    responses = np.array([r["B_read"]["mean"] for r in lights])
    params = np.linalg.lstsq(X,responses,rcond=None)[0]
    C,d,w = params[:3].T,params[3],params[4]
    tfit = np.linalg.lstsq(X[:,3:],np.array([r["B_tick"] for r in lights]),rcond=None)[0]
    sa2,sb2 = [float(np.mean([np.trace(row[f"{s}_read"]["covariance"])/3 for row in lights])) for s in "AB"]
    survey_hold=[]
    for x,t in [(np.array([.28,-1.17,.51]),2.4),(np.array([-.12,.17,-.80]),4.1)]:
        physical=stats(normal(B_loc(x,t),SB))
        predicted = C@x+d+w*t
        assert max(abs(predicted-physical["mean"]))<.005
        assert abs(tfit@[1.,t]-clock(t))<1e-12
        survey_hold.append({"unseen_lamp":x.tolist(),"A_tick":t,"B_tick":clock(t),
                            "predicted_local_mean":predicted.tolist(),"B_read":physical})
    velocity=[]
    for u in (-.6,0.,.6):
        velocity.append({"comparison_velocity_in_B":u,
                         "B_spectrometer_read":stats(normal(V_BIAS+V_GAIN*u,SV))})
    vv=np.array([r["B_spectrometer_read"]["mean"] for r in velocity])
    bias=vv.mean(axis=0)
    gain=(vv[2]-vv[0])/1.2
    assert min(gain)>.9
    vv2=np.mean([np.diag(r["B_spectrometer_read"]["covariance"]) for r in velocity],axis=0)
    report = {"lamp_records":lights,"held_lamps":survey_hold,"B_axes_from_lamps":C.tolist(),"B_offset_from_lamps":d.tolist(),
              "B_drift_from_lamps":w.tolist(),"B_clock_offset_and_rate":tfit.tolist(),
              "position_variances_from_lamps":[sa2,sb2],"independent_velocity_standards":velocity,
              "velocity_decoder_gain":gain.tolist(),"velocity_decoder_offset":bias.tolist()}
    return report,(C,d,w,tfit,sa2,sb2,bias,gain,vv2),B_loc,clock


def bank_report(calib,B_loc,B_clock,mirrored,rng):
    C,d,w,tfit,sa2,sb2,bias,gain,vv2=calib
    x=np.array([1.15,-.70,.60*mirrored])
    u=np.array([.32,.14,.23*mirrored])
    packets=[]
    for t in TIMES:
        records=rng.normal(x+t*u, np.sqrt(SIGX**2+t*t*SIGV**2+SA**2), size=(N,3))
        packets.append({"A_tick":float(t),"A_localization":stats(records)})
    design=np.column_stack([np.ones(3),TIMES])
    a,v=np.linalg.lstsq(design,np.array([r["A_localization"]["mean"] for r in packets]),rcond=None)[0]
    variance=np.array([np.diag(r["A_localization"]["covariance"])-sa2 for r in packets])
    vx,vu=np.linalg.lstsq(np.column_stack([np.ones(3),TIMES**2]),variance,rcond=None)[0]
    assert min(min(vx),min(vu))>0
    SX,SU=np.diag(vx),np.diag(vu)
    tB = (B_clock(TB)-tfit[0])/tfit[1]
    meanA = a+TA*v
    meanB = C@(a+tB*v)+d+w*tB
    meanV = (C@v+w)/tfit[1]
    VAA = SX+TA**2*SU+sa2*I
    VBA = C@(SX+tB*TA*SU)
    gainA = np.linalg.solve(VAA,VBA.T).T
    vgainA = np.linalg.solve(VAA,(C@SU*TA/tfit[1]).T).T
    added = 1/(4*MASS**2*sa2)
    VBB0 = C@(SX+tB**2*SU)@C.T+sb2*I
    VBB = VBB0+(tB-TA)**2*added*(C@C.T)
    Vcond = VBB-gainA@VBA.T
    VV = ((C@(SU+added*I)@C.T)/(tfit[1]**2)+np.diag(vv2/(gain**2)))
    # Acquisition follows freezing all forecasts. In the Gaussian benchmark
    # these positive phase-space quadratures evaluate the exact quantum
    # instrument. They are integration variables, not a particle trajectory.
    def sample(with_early):
        q0 = rng.normal(x,SIGX,size=(N,3))
        v0 = rng.normal(u,SIGV,size=(N,3))
        early = q0+TA*v0+rng.normal(0.,SA,size=(N,3)) if with_early else None
        dv = rng.normal(0.,1/(2*MASS*SA),size=(N,3)) if with_early else 0.
        return q0,v0,early,dv
    q0,v0,A,dv=sample(True)
    B=B_loc(q0+TB*v0+(TB-TA)*dv,TB)+rng.normal(0.,SB,size=(N,3))
    expected=meanB+(A-meanA)@gainA.T
    Xres=B-expected
    whitened=np.linalg.solve(np.linalg.cholesky(Vcond),Xres.T).T
    whitened_without_backaction=np.linalg.solve(np.linalg.cholesky(VBB0-gainA@VBA.T),Xres.T).T
    inside=[]
    for k in (1,2):
        observed=np.count_nonzero(abs(whitened)<=k,axis=0)
        rival=np.count_nonzero(abs(whitened_without_backaction)<=k,axis=0)
        probability=erf(k/sqrt(2.))
        assert np.max(abs(observed/N-probability))<.014
        assert max(rival/N)<probability-.09
        inside.append({"radius_in_predicted_sigma_units":k,"standard_normal_probability":probability,
                       "observed_counts_axiswise":observed.tolist(),
                       "if_early_measurement_had_no_backaction_counts":rival.tolist()})
    q1,v1,A1,dv1=sample(True)
    V=V_BIAS+V_GAIN*(((v1+dv1-DRIFT)@ROT.T)/CLOCK_AFFINE[1])+rng.normal(0.,SV,size=(N,3))
    V=(V-bias)/gain
    q2,v2,_,_=sample(False)
    B0=B_loc(q2+TB*v2,TB)+rng.normal(0.,SB,size=(N,3))
    Qres=np.cov(Xres.T)
    Qvar=np.cov(B.T)
    QB0=np.cov(B0.T)
    # A fixed route/plane label would discard the normal readout. The prior
    # exists in both sectors of the same x/y data and must be tested at B.
    normal=C[:,2]/np.linalg.norm(C[:,2])
    error_norm = float(np.linalg.norm(meanB-B.mean(axis=0)))
    error_v = float(np.linalg.norm(meanV-V.mean(axis=0)))
    np.testing.assert_allclose(Xres.mean(axis=0),0.,atol=.03,rtol=0.)
    np.testing.assert_allclose(Qres,Vcond,atol=.12,rtol=0.)
    np.testing.assert_allclose(np.cov(V.T),VV,atol=.03,rtol=0.)
    assert error_norm<.033 and error_v<.013
    assert np.trace(Qvar-QB0)/3>.95
    assert abs(np.trace(Qvar-VBB))<.20 and abs(np.trace(QB0-VBB0))<.20
    # Condition on which half of A's *recorded* Z readings supplied the
    # history. Check the corresponding change in B's different instrument.
    select=(A1[:,2]>meanA[2])
    expected_vel=meanV+(A1-meanA)@vgainA.T
    high_pred=float(expected_vel[select].mean(axis=0)@normal)
    high_obs=float(V[select].mean(axis=0)@normal)
    low_pred=float(expected_vel[~select].mean(axis=0)@normal)
    low_obs=float(V[~select].mean(axis=0)@normal)
    assert high_obs-low_obs>.30
    assert max(abs(high_pred-high_obs),abs(low_pred-low_obs))<.018
    return {"mirror_setting":"above" if mirrored==1 else "below","training_A":packets,
            "A_early_tick":TA,"held_B_tick":B_clock(TB),"B_tick_expressed_in_A_by_calibration":float(tB),
            "early_receiver_A":stats(A),"later_receiver_B":stats(B),"late_only_receiver_B":stats(B0),
            "velocity_read_on_different_copies_after_A":stats(V),
            "position_point_forecast_in_B":meanB.tolist(),"velocity_point_forecast_in_B":meanV.tolist(),
            "held_position_mean_error":error_norm,"held_velocity_mean_error":error_v,
            "position_covariance_forecast_with_A":VBB.tolist(),"position_covariance_forecast_without_A":VBB0.tolist(),
            "conditioned_B_covariance_forecast":Vcond.tolist(),"conditioned_B_residual":stats(Xres),
            "conditioned_B_interval_coverage":inside,
            "velocity_covariance_forecast_in_B":VV.tolist(),
            "added_late_position_variance_observed":float(np.trace(Qvar-QB0)/3),
            "added_late_position_variance_from_finite_meter":float(np.trace(VBB-VBB0)/3),
            "mean_normal_component_predicted_and_held":[float(meanB@normal),float(B.mean(axis=0)@normal)],
            "cut_on_A_early_report_z":float(meanA[2]),
            "B_normal_velocity_conditional_records":[
                {"A_z":"above_cut","count":int(select.sum()),"prediction":high_pred,"observed":high_obs},
                {"A_z":"below_cut","count":int((~select).sum()),"prediction":low_pred,"observed":low_obs}],
            "example_shared_trial_receipts":[{"trial_id":i,"A_tick":TA,"A_position":a_.tolist(),
                                      "B_tick":B_clock(TB),"B_position":b_.tolist()}
                                      for i,(a_,b_) in enumerate(zip(A[:12],B[:12],strict=True))]}


def run():
    rng=np.random.default_rng(202612032053)
    calibration,records,B_loc,B_clock=room(rng)
    panels=[bank_report(records,B_loc,B_clock,m,rng) for m in (1,-1)]
    assert abs(panels[0]["mean_normal_component_predicted_and_held"][1]-panels[1]["mean_normal_component_predicted_and_held"][1])>3
    return {"scope":"Commissioned quantum benchmark with an independently surveyed 3D laboratory and two affine readout clocks. No native bulk geometry or proper-time identification is assumed.",
            "shots_per_bank":N,"commissioned_reference_mass":MASS,
            "survey_and_spectrometer_calibration":calibration,
            "held_receiver_studies":panels,"independent_quantum_propagation":quantum_check(),
            "plane_only_indistinguishability":"Reflecting the source's z mean and z velocity leaves every A x/y localization probability unchanged at all times in this model."}


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--verify",action="store_true")
    args=arg.parse_args()
    raw=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.verify:
        assert raw==OUT.read_text()
        print("Verified held position and velocity, measurement backaction, mirror and independent quantum checks.")
    else:
        OUT.write_text(raw)
