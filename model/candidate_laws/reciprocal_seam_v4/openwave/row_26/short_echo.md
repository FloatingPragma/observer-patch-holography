# One sender measures three source changes in two counts

**Averaging the launch over twelve colour directions removes a false phase signal.** On prepared Level 4 trials, observer 290 needs two local match frequencies and one frequency from 288. These three numbers give the three regional entropy derivatives, the mean exchange action and the longitudinal pressure on the stationary family. A fourth reading at 483 checks the construction. Two counts suffice per trial. Estimating frequencies requires many fresh trials.

[Readings](short_echo.json) · [Replay](short_echo.py) · [Two-partner test](test_short_echo.py) · [Controls](test_short_replay.py) · [Starting orders](test_echo_origins.py) · [Scalar proof](ShortEcho.lean) · [What a geometry must predict](../row_27/nested_rays.md)

## 2a · Records

Use [the same six holders](six_radii.md), numbered 0 to 5 in order 288, 291, 290, 481, 483, 480. These are simulated follow-ups on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The common electric phase cancels. Keep the exterior and all services. A turns 12,34 and B turns 01,23,45. Each holder counts continuing records including waits.

Require the unprobed preparation to be stationary under A and B separately. At 290 replace the local colour by a ray drawn uniformly from the four [common bases](one_visit.py). This consumes the old correlations at 290. Start immediately before A, or let the first unprobed A run and start immediately before B. After two counts measure in the launch basis. Compare the ray label with the sender's log. Count every trial, including failures. No other holder has to read during the two counts. The two receivers on each matching order can read together.

| Match probabilities multiplied by 96 | AB at 288 | BA at 290 | AB at 290 | BA at 483, held out |
|---|---:|---:|---:|---:|
| Dephased | 44 | 44 | 44 | 44 |
| Outer | 46 | 45 | 45 | 45 |
| Middle | 44 | 45 | 44 | 45 |
| Inner | 44 | 44 | 46 | 44 |
| Even inner | 44 | 44 | 42 | 44 |
| Diluted three | 44 | 44 | 42 | 44 |

The final two columns of each six-entry hit list in the receipt are the one-count controls at 288 and 483. Both are 1/3. The raw table uses the full preparations. For entropy slopes use the differences at the common uniform reference I/729 as in [the regional experiment](six_radii.md#three-regional-responses). For a mixture I/729 + t times the difference of two preparations, multiply the difference of their rates by t. No initial layout is selected from the measurement results.

The [test over all 36 sender and receiver choices](test_echo_origins.py) finds no change at one count on the seven stationary examples. At two counts the outer, middle and inner changes have rank two with AB and rank one with BA. AB misses the middle change. BA misses the inner and treats the other two alike. Thus both starting orders are necessary for this two-count, single reset and averaged match protocol to distinguish all three changes. Three scalar rates suffice.

## Why it works

For two encounters name the partners in order and let q be their odd exchange probability immediately before interacting with the probe, moving disjoint earlier turns into the preparation. For two stays or two transfers the match probability is (5+3q)/12. One transfer gives (7−3q)/12.

To see this, follow the measured output by moving each transfer back with a swap. A stay has turn (I+iS)/√2 up to phase, a transfer the opposite sign of i. Trace the two-turn product over the probe to obtain

    K = [(3+i(s₁+s₂))I − s₁s₂ S₁₂]/2,

where each s is ±1 and S₁₂ exchanges the two partners. The twelve-ray second moment gives the [hit effect](six_radii.md#read-the-changes-remotely) (3I+K†K)/12. This proves both formulas, including for correlated partners. A common unitary rotation of their colours leaves the result unchanged.

Let o,m,i be the unprobed link odds at 01,12,23. By [stationarity](one_visit.md#1--how-far-the-comparison-reaches) the same odds apply at separations 1,2,3 on the preparation list 0,1,3,5,4,2.

* AB to 288 transfers twice. The partners 1 and 0 have q=o.
* BA to 290 stays twice. The partners are 3 and 1 after 01 turns. The commutator on 013 vanishes by reflection, so q=(o+m)/2. BA to 483 transfers twice via 3 and 4 after 45 turns. Reflection on 345 gives the same q.
* AB to 290 stays twice. Its partners are 1 and 3 after 34 turns. A stationarity moves the 34 turn to the inverse turn on 12. The commutator on 123 vanishes by B stationarity as in the linked proof. The remaining average is q=(o+i)/2.

For match frequencies a,b,c in the first three columns put x=4a−5/3, y=4b−5/3, z=4c−5/3. Then o=x, m=2y−x, i=2z−x. The [action and score](stationary_action.md) in the same units follow directly,

    Q = 4x + 8y + 4z,        ⟨K_exchange⟩ = π(−x+4y+2z)/2.

The source comparison still needs its stationarity premise. For the sharp marker at 288 the supplied nonstationary BA control starts with that marker immediately before B. Its held reading differs from b by −1/16. A negative inferred i flags a failed inference. The tests also give opposite phase preparations with the same three initial odds and different rates. With a separate initial measurement the [one-visit protocol](one_visit.md) remains shorter.

## 2b · Two null readings and one amplitude

Now let a,b,c denote **differences of the raw match frequencies**. For any two stationary arms the [regional instrument](six_radii.md) gives H′ⱼ=ln(2)Dⱼ/(2400j) and

    (D₁,D₂,D₃) = (−36a+72b+72c, −96a+528b+360c, 168a+1488b+840c).
    U = 2(D₂−D₁)/3 = −40a + 304b + 192c,
    V = 2(D₃−D₂)/5 = 528a/5 + 384b + 192c.

**The longitudinal pressure change vanishes and both predicted shell means agree exactly when a=b=0.** Then U=V=192c. For the inner change c=1/48 gives 4. The even inner reverses the sign. The [Lean check](ShortEcho.lean) proves this scalar reduction assuming the match and regional formulas. For absolute error e on each difference allow 4e on pressure, 64e on Q, 14πe on mean action, 536e on U, 681.6e on V and 225.6e on their difference. Two measured frequencies each accurate to ε give e=2ε. A finite null bounds the deviation.

For example, assume the [nondecreasing spatial profile and regional identification](six_radii.md#resolution-on-the-interior-of-the-two-shells) exactly. At nominal a=b=0 and c=1/48 the interior lower bound U−7(V−U)/5 has gain 15696/25 and the upper bound V+9(V−U)/11 has gain 9528/11. At ε=0.000005 per rate in each arm the normalized spatial response on [1.5,2.5] lies between 3.99372 and 4.00867. This is a conditional sensitivity calculation. It permits a pressure change up to 0.00004 in colour units.

What remains is an independent test on those regions. At area radius jL set κ=ln(2)/(2400·8πηL²) with length L and area coefficient η fixed separately. Stationarity at fixed volume predicts fractional area slope −2κDⱼ/j³. [Rim records](rim_action.md) would measure this through −2Bⱼ/3 where B is the fractional change of V/R³, here V denoting proper volume. Agreement on ratios alone leaves κ unidentified. Identification of the same mechanical stress, the physical regions, the independent coupling and [the clocks and rays for a free release](../row_27/nested_rays.md) remain open.

### What would close the implication

Apply the [matched regional hypotheses G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L252-L293) on copies of the same preparation. Keep the event, transported frames, vacuum and clock convention fixed. First establish that the selected regions are the proper balls used by the area instrument. Independently vary lengths and durations in the matter action and measure work and momentum flux. Test equality with the normalized modular contraction and conservation including work at switches. A [held end](mechanical_wall.md) is a control for apparatus work. An action mean alone cannot supply its metric derivative.

Independently establish the ordinary calibration before the inner intervention. Compare the entropy slope to minus η times the measured area slope at fixed proper volume, including all errors. Repeat on enough independent timelike directions for the claimed tensor components and bound the regional errors at the claimed scales. Three radial weights alone do not span a symmetric spacetime tensor. With the hypotheses discharged, propagate their bounds through the regional theorem and the applicable static or optical comparison. A direct resolution of a weaker final pull is unnecessary for that implication.

## A control against a false delay

Hold the [signed sender and detector](../row_27/local_contrast.md) fixed. On the inner change, the count-four shift of X+iY at 288 per unit preparation difference is (−1+i)/32. Interchanging colours 1 and 2 in both backgrounds gives (−1−i)/32. Interchanging 2 and 3 gives (−1+i)/64. The entire match row stays fixed. Multiply these shifts by 1/128 on the mixed preparations. A rotation of the background relative to the probe can reverse a phase with unchanged source scores. This signal alone cannot calibrate a gravitational clock.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.short_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_short_echo" "$m.test_short_replay" "$m.test_echo_origins"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ShortEcho.lean)
~~~
