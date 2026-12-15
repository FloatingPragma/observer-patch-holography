# Does the mobile charge clock locate a change in electric strength?

**The two rest clocks predict the lowest frequency in a three-receiver electric response. A second pulse separates that frequency from the strength of the interaction.** Across two fields, resting and moving launches and 18 frequency comparisons, the recovered coefficient agrees with 1/108 within 7 × 10⁻⁸ on the rounded reports. With no calibration of that coefficient or detector gains, one measured ratio predicts [two changes on a stronger plate](#2a--an-unseen-field-without-a-calibrated-meter). Pooling the same kind of measurements on six receivers erases the first response altogether, while separate launches still resolve the transition.

[Terminal reports](interband.json) · [Direct propagation](interband.py) · [Checks](test_interband.py) · [Independent clocks and arrivals](../../research/native_pairs/MOTION.md) · [Different thresholds on a holding matching](threshold_split.md)

## 2a · One lower, two electric experiments

A prepares the [charged cable](../../research/native_pairs/CABLE.md) at f = 0 or −1. C supplies the previous addition, withdrawal and electric plate comparisons. D₀,D₁,D₂ compare their terminal reports on the [booked mobile array](../../research/native_pairs/README.md). Repeat with six receivers for a control. These are calculated follow-ups on v4 contacts with supplied sites and reversible routing. The sites have no assigned archive coordinates. The second cable, neutral flags, phase alignment and control of preparation and measurement are apparatus. Each launch uses **one lower**. A random mixture of launches suffices. No rule for filling a vacuum is assumed.

Use the accepted orbital of A's 72-round preparation. The [replay](../../research/native_pairs/visit.py) retains its refusals and yield separately. Every terminal probability below is per prepared launch, including every outcome of the later pulses. A visit uses one charged exposure, one neutral mix V, opposite shifts by one receiver and the three neutral exposures implementing V†. Compare n completed visits on each participant's records. Use matched idle waits in place of omitted plates. The visit count excludes initial preparation and final analysis. No comparison between different clocks in seconds is assumed.

For L receivers take a phase increment k = 2πj/L across the array. The two signs of the low orbital evolve by

    W(k) = [ cos k   sin k ] diag(exp(−im), exp(im)),
           [−sin k   cos k ]
    cos E = cos k cos m,       0 < E < π.

The [measured phase of addition plus the measured phase of withdrawal](../../research/native_pairs/clocks.py) gives 2m at k = 0. Separate [arrival measurements](../../research/native_pairs/frequency.py) give E at k = 2π/3. Use the previous winding conventions. Prepare the sign with eigenvalue exp(iE) by setting the input polarisation from the clock midpoint and the formula for W. At k = 0 this is simply the second sign. Call the orthogonal sign changed. Preparing the signs, reading their projections and comparing the launch phases are supplied operations. The propagator in the replay uses both physical cable positions and the original site steps.

**First comparison.** At each receiver apply the same signed electric hold between V and V†. The two routes use the previous field settings −1 and −2 with all unused prices retained. Sending the lower costs +3 or −3 times the electric coefficient χ by the difference of field squares. The pulse on the signs is exp(−iθJ), with θ = 3χ and J = V† diag(1,−1) V. Reverse the two field assignments to reverse the pulse. At delay n apply V, count the first route across all receivers and keep both cable positions. Let I(n) be the probability after the negative pulse minus that after the positive pulse.

**Second comparison.** On fresh copies apply the positive pulse. Measure the changed sign immediately for the rate s. On others wait n visits, apply the negative pulse and measure the same sign for P(n). Thus P reads a transition after a reciprocal pair. The two methods ask different terminal questions.

## 1 · Which frequency can appear first?

Let A be the squared off-diagonal element of J between the two eigenlines. Inserting V gives J with off-diagonal entries i,−i and zero diagonal. Inserting W gives A = sin²m / sin²E. Then

    s = A sin²θ,
    I(n) = A sin(2θ) sin(2nE),
    P(n) = 4s(1−s) sin²(nE).

Indeed the first pulse is cos θ I₂ − i sin θ J. The difference of the two route rates keeps just the interference of J with the unchanged input. In the reciprocal experiment the return amplitude is (1−s) exp(inE) + s exp(−inE). Subtracting its squared modulus from one gives the last formula.

For the supplied low orbital and an arbitrary array length, E lies between m and π−m. Thus the lowest possible positive frequency of these nonzero transitions after folding into [0,π] is **2m**, achieved at k = 0. The uniform pulse preserves k. On three receivers the other two launches have frequency 2π−2E(2π/3) above 2m. The uniform mixture of the three launches retains the low line with one third its original coefficient. A common price shift against the store changes addition and withdrawal in opposite directions and preserves their sum. Either separate price would give an ambiguous forecast under this change.

## 2a · Held electric comparison

Use n = 1,…,512. At bin j set ω = 2πj/512. For each outcome use four delay distributions (1±cos ωn)/512 and (1±sin ωn)/512. Half the difference of the cosine means minus i times half the difference of the sine means gives the Fourier mean, marked by a hat. The delay log determines the frequency before any receiver outcome. In the reciprocal runs read the shifted stops n+1 and n−1 with the same weights at n. The maximum wait is 513 visits.

| f | Clock sum in radians per visit | Nearest low bin | Pooled abs(Î) at bin 2 | Pooled abs(Î) at bin 7 |
|---|---:|---:|---:|---:|
| 0 | .08112440 | 7 | .00086055 | .00696905 |
| −1 | .02753219 | 2 | .00838524 | .00048507 |

Use bins 1,2,3,6,7,8 for k = 0 and 170,171,172 for k = 2π/3. The independent arrival intervals place the folded moving frequency nearest 171 in both fields. The clock and plate midpoints predict the complex route means within 10⁻⁷ on the rounded data. The finite bins sample a line spread by a finite window. There is no hard cutoff in these bins.

Now use the **separate** launches at each k. Subtract the two shifted P values and use the equations above. For any delay weighting with resolved denominator,

    K = [P̂(n+1) − P̂(n−1)] / [2(1−s) sin(2E) Î] = tan θ.

In particular this division cancels A and the oscillation history. It does not require fitting a propagator to the observed variation. The sign of sin(2E) matters for the moving test. Use E on its independently calibrated branch. Multiplying the measured denominator by the tangent of C's independent plate angle predicts the held complex numerator within 2 × 10⁻¹¹ in all 18 cases. Inverting instead gives arctan(K)/3 on the short branch, the electric coefficient quoted above.

**Control.** Let the receiver apply the second pulse only with probability (1 + cos(2πn/512))/2 at actual stop n, with an idle hold otherwise. All trials still count. The apparent real coefficient now spans more than .01 on each set of bins at each field and pitch. This is an error in implementing the receiver. A change of the second interaction with the same time dependence could imitate it. Testing the plate schedule matters.

## 2a · An unseen field without a calibrated meter

Keep one plate hold in every trial. Change its starting fields on the two routes to (−1,−2), (0,−2) or (1,−4), labelled 1,2,5. These fields are separate from f on the moving cable. For each setting retain the dormant price and supply the compensating exterior, coherent return and identical dwell. Sending the lower changes F to F+3 on the selected link and the opposite report accordingly. Its price difference is (6F+9)χ. Thus half the difference between the two route prices is jθ at setting j, with θ unknown. Swap their assignments for the negative pulse. The common phase at setting 2 survives in the propagation and cancels in probabilities.

Use only f = 0, k = 0 and n = 17 for training. The negative-minus-positive route contrasts give r = I₂/I₁ = 1.996914374. Keep setting 5 unseen. For the held measurements use n = 53, both f and both k values. Also take a separate changed-sign detector immediately after the pulse and define Sⱼ as the average of its two polarity rates minus its idle rate.

For any fixed input and subsequent flight, each final probability is linear in the preparation immediately after the pulse. Expanding exp(±ijθJ) shows that the difference of the two rates is proportional to sin(2jθ), while the average minus idle is proportional to sin²(jθ). Each proportionality factor can depend on the launch, flight and detector. They cancel within each ratio. This works for a general input without a stationary-line requirement. Thus r = 2 cos(2θ) and

    I₅/I₁ = r⁴ − 3r² + 1 = 4.93848719,
    S₅/S₁ = (r² + r − 1)² = 24.84605164.

Offsets and gains may differ between training and either held measurement, provided they are fixed within each comparison. With separate affine gains the [test](test_interband.py) finds errors below 4 × 10⁻⁷ and 6 × 10⁻⁵ on the rounded data. A changed price adding 1/108 only on |F| = 4 leaves both training settings untouched. It moves the held ratios to 5.25834 and 28.2442. The held test distinguishes these two field dependences without estimating a mass or fitting an interaction. It does not identify a unique price law between or beyond the tested fields.

For absolute error ε ≤ 10⁻¹⁰ per recorded rate the errors on the contrasts are at most 2ε. The observed training denominator exceeds .027, giving error below 2.3 × 10⁻⁸ on r. The polynomial slopes are bounded by 20 and 50 here. At the held settings the smallest absolute denominators exceed 6 × 10⁻⁶ and 9.7 × 10⁻⁸. Using (1+|ratio|)2ε/(|denominator|−2ε) and adding the training error gives total ratio errors below .00022 and .063.

**Calibration limit.** The ratios alone keep the ambiguity θ → ±θ modulo π. A common change in plate duration and inverse change in χ also leave all pulse angles fixed. A reference phase depending on the route can imitate an electric price. The absolute reading above uses the short branch, registered polarity, matched dwell and independent clocks. The held test probes the square-price prediction against changed field amplitude. It supplies no extra momentum scale.

## Why an even array loses the signal

On six receivers, pool all six launches equally before comparing the two route rates. Each is 1/2. A launch at k+π has W(k+π) = −W(k) and therefore exchanges the selected and changed sign projectors. The two contributions to I cancel. The reciprocal transfer is still present. At 127 visits the **separate** k = 0 and π trials both give .00252622 at f = 0 and .00298712 at f = −1.

The cancellation extends to any even array with these launches. On the low orbital let B multiply the sign pair at receiver j by (−1)ʲ. The sum Λ of the selected rank-one launch projectors satisfies BΛB = I − Λ. Every directed shift anticommutes with B and every local sign operation commutes with B. Hence any common sequence of visits and local sign pulses preserves this identity by conjugation. At every receiver the diagonal two-sign block must be I₂/2, or I₂/(2L) per random launch. Even a spatially varying sequence of pulses leaves these local rates unchanged. The [test](test_interband.py) checks seven such steps. Coherent comparisons across sites, changing the preparation and retaining the launch label are different experiments.

## Resolution and remaining premise

The prior clock and moving-arrival comparisons use their original simulated trials, seeds and winding assumptions. Allow 3.2 × 10⁻⁹ error in 2E from those intervals including rounding. For the new ratios require absolute error ε ≤ 10⁻¹⁰ in each binary rate including preparation, timing, analysis and rounding. Each difference of Fourier means costs at most 2√2 ε. With measured |Î| < .026 the denominator error is at most 2[(ε + 3.2 × 10⁻⁹) .026 + 2√2 ε]. Each measured denominator exceeds .0000025 and |K| < .03 in the standard runs. The resulting K error is below .00013 and the coefficient error below .000044. These are instrument requirements. The smaller deviations above are numerical replay checks.

**Operations and scope.** The [two-position cable](../../research/native_pairs/cable.py) uses ordinary charged and neutral contacts. Its opposite sign requires the reference flags and controlled phase flip. The [site steps](../../research/native_pairs/visit.py) book storage, coherent shifts and decoding, and the [plate](../../research/native_pairs/clocks.py) uses electric holding prices without exchange. The route and sign instruments and the plate choices are supplied. The replay evaluates the prescribed electric differences. It does not construct the complete external fields and controllers on one deposited tree. No filled-array or double-occupation correction is needed.

This establishes an electrical response tied to the sum of two charge clocks in a selected mobile branch. Its frequency dependence can disappear with the receiver array. The [holding gaps](threshold_split.md) use a different matching, inventory and clock. The [two-charge kick](pair_kick.md) uses a spatial phase change. Neither is identified here with the present pair frequency. The measurement corrects for motion on this branch and tests the external plate strength. It cannot identify a scale dependence of a mutual interaction in free matter, the lightest charge of the full law, a physical momentum transfer or an absolute mass. The electric price itself remains a declared term. The onset of running remains open.

In the [receipt](interband.json), divide angles and probabilities by 10¹². The three- and six-site entries are pooled negative and positive pulse rates at the listed stops. The opposite entries are k = 0,π reciprocal transfers. Single rates are ordered by k = 0,2π/3. For each scan bin, four rows correspond to +cos,−cos,+sin,−sin. The first four columns are pooled then selected route probabilities in pulse order −,+. The final four are shifted reciprocal probabilities at n+1,n−1, first standard then control.

The `stronger` comparison gives settings 1,2,5 and changed 5, each with columns k = 0,2π/3. The first four rows give negative then positive route rates at 17 then 53. The last three give immediate changed-sign rates with negative, positive and idle pulses.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.interband"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_interband"
~~~
