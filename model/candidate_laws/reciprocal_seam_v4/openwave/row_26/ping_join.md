# One charged terminal recovers the entropy of eight joint replies

**At holder 4, ask at write two, discard the answer and ask again at four.** The last frequency predicts the entire table from comparing two earlier charge records, even when the identity of the first questioner is hidden from 4. Resolving one extra position at write two erases this recovery for every later test on the released guide.

[Eight outcomes](ping_join.json) · [Calculation](ping_join.py) · [Replay and errors](test_ping_join.py) · [Action calibration and signal](../row_27/charge_ping.md)

## 2a · Same charge marginals, two signs of entropy response

Use the [stationary launches](../rest_reference/reply_span.md) on 2,3,4 = 1370901768, 1370899716, 1370899719, entry 1235. Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. Supply plus with probability (1+t)/2 and minus otherwise, one lower, fixed exterior and calibrated turns A=23 then B=34. Use fresh copies and matched local continuing records including waits.

* Draw J uniformly from 2 and 3 independently. At launch only J asks for the lower. Keep its answer X. All binary tests preserve the alternatives within a miss.
* Holder 4 asks for the lower at write two, producing Y. For the full table compare (J,X,Y) after the run. Count every attempt. For the blind test withhold J,X, discard Y and keep only 4's terminal hit rate r at write four. No choice depends on a previous answer.
* Independently calibrate p by the chance of crossing 23 in one contact from a sharp launch at 2.

Put D=2(r−1/3)/p. Write joint masses in order J=2,3. The masses at X=yes,Y=yes are (p²,p(1−p))/6. The masses at Y=yes are (1/3+D,1/3−D)/2. The row totals at each J for X=yes,no are 1/6,1/3. These determine all eight entries. Both the (J,X) and the (X,Y) laws are fixed across the family. Losing J hides the entire change from the latter table. Counting the independent setting in the entropy adds a constant log 2, so the contrasts also hold for H(X,Y | J).

| Field | r on plus | r on minus | ΔH, t from −.75 to −.25 | ΔH, t from .25 to .75 |
|---:|---:|---:|---:|---:|
| −1 | .31774329 | .34892337 | +.00625502 | −.00625276 |
| 0 | .31799149 | .34867518 | +.00607149 | −.00605148 |

Both steps **increase** the independently tested incoming action by the same amount within each field. The preparations have identical undisturbed charge snapshots. Exposure, detector work and entropy are distinct readings.

## Why the later frequency suffices

Use the [two-turn notation](../row_27/charge_ping.md). Write y=ρ₂₄. At the input all three position rates are 1/3. On asking 2 and discarding X the far change from 1/3 is D=2p Re(v y conjugate(k)). Indeed BA has far row (x²,xv,conjugate(v)k), and erasing coherence 23 contributes zero since the first turn has zero net transfer. Asking 3 instead leaves only coherence 24 and gives −D. A first yes fixes the position, giving the two joint yes masses above.

Averaging the two launch questions kills coherence 23 and halves those with 4. At the first turn the unqueried preparation would transpose. Hence after A the averaged 24 entry is conjugate(y)/2. After B all diagonal entries are 1/3 and the 23 entry is k conjugate(xy)/2. Asking 4 preserves that entry. Contracting with the same far row two writes later gives r−1/3=p² Re(v y conjugate(k))=pD/2. If 2 also asks at write two, both answers discarded, the three positions are fully resolved and the remaining guide is the uniform mixture. Even an arbitrary later adaptive instrument with fresh memory and no earlier records then gives identical laws across t. The additional measurement changes the detector physically.

## 2b · What would test gravity?

With absolute errors ≤10⁻⁵ on p and r, |D|<.063 and p>.4996 give error below 4.14 × 10⁻⁵ on D. Each of four initial-yes entries costs at most .34 × 10⁻⁵ and each other entry at most 2.41 × 10⁻⁵. All entries stay in (.04,.25). The entropy error is bounded by half the summed absolute error times log(.25/.04), since changes sum to zero. Thus the first finite contrast exceeds **.0058 nats** after both endpoint errors. The second is below −.0058.

The [shared-record bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L134-L160) would force a positive curvature residual on the first contrast if the joint and sender-blind contrasts were independently identified as s and sLum on one proper ball, and the luminous stress, area and stationarity allowances obeyed eb + η ea + es < .0058. The measured sender-blind contrast is zero. Nothing here identifies that as a luminous stress measurement. The registers are two observer records on one guide, with no independent proper volume, area or cold radial profile.

A useful exclusion follows already. At fixed volume, a common η and a fixed **mean score on one release** for area would give the same area increment on both steps by linearity in the launch lottery. Thus at least one |ΔH + η Δarea| exceeds .0058. By the mean value theorem the absolute derivative somewhere exceeds .0116 per unit t. This tests stationarity across the family, leaving a single reference open. It includes any fixed feedback tree on one release. After the complete position read with no earlier information, even nonlinear statistics of later frequencies give zero area response. An independent nonlinear survey retaining earlier comparisons remains open. Neither the ordinary Newton strength nor the profile of an excess follows from this entropy test.

## Two releases and one reference

On two independent copies record whether the complete words (J,X,Y) match. Let C be this frequency. The four varying masses are u±x and v∓x with

    u=(2−p)/12,   v=(2+p)/12,   x=x₀−b t,   x₀=p(1−2p)/12,
    b=[r(−1)−r(1)]/(2p),       F(x)=atanh(x/u)+atanh(x/v).

Summing squared masses gives C=constant+4x². Differentiating the entropy gives H′(t)=2b F(x). Thus **one calibration of p** predicts the ratio needed for H′+g C′=0 at t=0, namely g=F(x₀)/(4x₀). At the balanced point x=0 both first derivatives vanish and 12/(4−p²) cancels the second derivatives. On the two fields the t=0 gains are 3.199971 and 3.199742. Holding each gain fixed at t=.75 gives residuals −.0001686 and −.0001579 nats per t. These are calculated targets. Resolving the small blank derivative requires additional precision.

Every fixed mean on two independent releases is quadratic in t. For its stationarity residual R=H′+g C′ the combination R(−.75)−R(.75)−3[R(−.25)−R(.25)] therefore cancels the entire detector term. In the series for F, the linear term cancels and every higher power contributes nonnegatively by the binomial expansion. The cubic term alone gives

    max |R| ≥ b⁴ (u⁻³ + v⁻³)/16 > .00003

on these four references, using b>.03, u<.126, v<.209. This leaves nonlinear functions of estimated rates open.

The [finite first law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L136) concerns a differential at fixed operators. The eight-word Shannon differential equals the reference surprisal pairing. The matching test supplies no independent bulk and edge identification and no conversion from coincidence to proper area. Its held failure tests a stronger proposal of stationarity with that one gain across references.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.ping_join"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ping_join"
~~~
