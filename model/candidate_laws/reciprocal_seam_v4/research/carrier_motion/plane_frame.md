# Do two moving teams recover the same pulse?

**2b · Consensus geometry.** L measures R moving at (.2,.4,.4) in its three axes. R independently recovers the inverse comparison. Both infer speed .6. They assign different times to the other team's marked event. L puts R's mark 1.5625 units after its own. R puts L's mark 1.5 units before its own. Their transformations compose to the identity within the calculation errors. Equal mark numbers played no role.

**2a · Observer measurements.** For seven preparations from the [single regular patch](plane_motion.md), L's earlier readings and the frame comparison predict all 210 complex interference means at the moving R receivers. Changing the timing or the detector filter breaks the prediction.

[Preparation](plane_frame_source.py) · [Signed comparisons](plane_frame_source.json) · [Inverse](plane_frame.py) · [Results](plane_frame.json) · [Independent checks](test_plane_frame.py) · [Finite algebra](PlaneFrame.lean)

## What is supplied

This is a calculation on the enrolled regular planar limit of Reciprocal Seam v4. The inputs reuse [the original pulse readings](plane_source.json). The new comparisons are calculated means, without archived clicks or a claim of sampling precision. They require access to the two Wick channels in the single transition space, reciprocal phase references, matched trials, calibrated gains, fixed affine arrays, and local rest filters. The hidden boost and placement specify the moving test apparatus in the generator. The inverse uses only the comparisons. Recovering a moving material observer or a light return on the irregular carrier remains open.

For future null k = (E,p,±q), use the metric η of signature (+−−−). Each team's lag h and smoothing s act with factors exp(−ih η(U,k)) and exp(−s η(U,k)) in that team's future unit direction U. Either multiplier is implemented by the half sum and signed difference of its two branches on the original surface. In particular a normal drift needs both channels. On a finite complete set of transition modes, the faithful reference proportional to exp(−δ H) with vacuum entry zero in H and mode energies η(U,k) gives this clock step at modular parameter −1 on the corresponding vacuum coherences. Access to that algebra and reference is supplied. One write records the comparison. L uses 2⁷⁶ writes per pilot interval, R uses 3 × 2⁷⁴. Each team obtains its own conversion from the delayed pulse. Neither the restricted modular action of one home nor a common clock rate is assumed to follow from a dependency order.

## The comparison

Write σ = 1/8192. A source at X uses width 1−σ along U, a detector at Y uses σ along V. For Z = Y−X−i[(1−σ)U+σV] the reciprocal scalar comparison S is −η(Z,Z). Every complex number stands for two signed reference measurements. The reader admits 40 × 10⁻²⁴ per real component at the meter, before undoing the gains.

* A local unit-width pulse gives the phase at coincidence, the lag from the imaginary reciprocal and planar distances at equal marks. The mixed normal readings vanish on the local plane and the signed derivative pair at coincidence is two. These are calibration checks on each moving test set.
* In either direction, use four settings on each plane. Take the origin, one delayed pulse, and two independent planar offsets. Moving the source by a changes S by 2η(Z,a)−η(a,a). Three differences give the time and two tangential coordinates. The source normal derivative 2Z³/S² gives the fourth.
* Repeat at the four receiving settings. Differences of the recovered real parts fix the clock and two spatial directions. The imaginary parts separately check the velocity. At the first receiving event, four receiver derivatives give the remaining direction M through η(Z−a,M). The last component requires Z³ distinct from zero in this test. This takes 16 scalar readings and eight signed derivatives per direction. The reverse experiment independently checks the comparison.
* Six additional beams test the velocity without the inferred range or epoch. For source envelopes (1, ±.8 eⱼ), subtract σ from the change of imaginary reciprocal divided by twice R's lag. The paired answers are (1.45,1.05), (1.65,.85) and (1.65,.85). Each difference divided by .8 times the sum gives one component of velocity within 4 × 10⁻¹². The limiting Doppler factors along and against the velocity are .5 and 2. The beam tests use finite angular spread.

Absolute time zero, common handedness and a common choice of unit remain conventions. A single axial frequency ratio would confound a transverse boost and an unknown direction. Discarding signed normal data leaves a reflected alternative.

An unknown constant phase per direction is also recoverable. Index S by the two source and receiver clock tags, with calibrated positive lags h and k. The mixed difference S₁₁−S₁₀−S₀₁+S₀₀ equals 2hk η(U,V), strictly positive for the two future directions. If a fixed phase multiplies every complex reading in this direction, its inverse multiplies this difference. The fifth test injects (3±4i)/5, then uses only the measured mixed difference and known gains to recover both frames. The same convention must carry across the two channels and the pulse trials. An independent unknown phase on every shot would evade this calibration.

## Held observations and controls

L fits the seven launches from its own four square readings and one fourth-power reading each. Remove the local smoothing before transforming the source envelope. If P = (α−σ,b) and the recovered affine map is X′ = d+FX, then R receives FP+σ(1,0,0,0). The common line is X+λP. The detections at either team separately weight that line with the local filter. At each R mark use the transformed time component to identify the corresponding L event.

Five receivers at three R marks yield 210 complex readings. The predictions agree for every reading. Giving the two marks equal temporal origins fails on all 210. Transforming the already smoothed envelope fails on all 210. Reversing the normal preserves the scalar and fails on all 105 derivative readings. Changing one clock count calibration or a single tag's sign also fails. Separate spectral quadrature checks both branches of all 48 frame readings and the first ten moving readings of the tilted pulse at absolute error below 10⁻⁹ in unscaled units. That numerical comparison is a check of signs and normalization. The tighter intervals use the analytic integral.

At the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
for j in plane_frame_source plane_frame
do
    .venv/bin/python -B -m "$m.$j" | cmp - "$d/$j.json"
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_plane_frame.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/PlaneFrame.lean")
~~~
