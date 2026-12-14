# One shared visit measures the whole stationary colour score

On changing inputs the [three-stop comparison](#the-score-without-stationarity) recovers the same score using reports from all six holders.

**Observers 290 and 481 choose the same random colour basis and write down their answers. After one A visit 290 writes a second answer. Three frequencies of agreement across fresh trials give all six longitudinal scores, the pressure, and the three regional entropy derivatives at the uniform reference.** The comparison works for every preparation of these six equal-charge three-colour holders stationary through each matching separately, including entangled preparations. There is no need for an addressable phase pulse or a known number of markers.

[Detector and readings](one_visit.py) · [Receipt](one_visit.json) · [Local identities and controls](test_one_visit.py) · [Single-observer test](test_one_visit_reset.py) · [Scalar implications in Lean](OneVisit.lean) · [Pulse comparison](central_pair.md) · [Regional comparison](six_radii.md)

## 2a · Three frequencies from one record format

Use the [balanced Level 4 guide](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The holders 288–291–290–481–483–480 have indices 0 through 5. A serves 12,34 and B serves 01,23,45. These are simulated follow-ups. Keep the common exterior and all visits live. Each holder counts continuing records from a matched release including waits. Supply equivalent copies, timing of the analysers and a common basis drawn uniformly from the [four bases](../consensus/duration_source.md).

Immediately before A, 290 and 481 measure their own colour in that basis. Name the results a and b. Immediately after A, 290 measures again in that basis and records c. Compare the three answers later, without dropping any trial.

| Frequency | What agrees | Pair inferred on an unprobed copy |
|---|---|---|
| u | a=b | p₂₃ = 1−2u |
| r | a=c | p₁₂ = 3−4r |
| h | b=c | p₁₃ = 1+2u−4h |

Here p is the probability of an odd comparison, the expectation of (I−swap)/2. **The table itself needs no stationarity.** In the four bases the operator for two equal outcomes averaged over the basis is (I+swap)/4. Thus the unprobed match probability is (1−p)/2. Conditional on a,b the measured position 2 holds a. In the chosen basis the diagonal of its output after the half turn with 1 is the average of its own and 1's distributions. The commutator with the projector onto a has zero diagonal. The turn on 34 has no effect on c. Summing over a,b gives r = 1/2+(1−p₁₂)/4 and h = u/2+(1−p₁₃)/4. The test independently multiplies the measurement operators for all 108 basis and outcome combinations on the entire local 27-dimensional space. Correlations with the remaining holders are allowed.

## 1 · How far the comparison reaches

Now require invariance of the unprobed ensemble through A and through B. In particular each squared layer preserves it. A squared half turn is the swap. The two layer permutations (12)(34) and (01)(23)(45) generate both reflections and rotations of the list (0,1,3,5,4,2). This is a permutation of reports used in the proof. No spatial circle is assumed. The cube of the rotation reverses the path. Write o,m,i for absolute odd rates at list separations one, two and three. Thus p₁₃=o, p₁₂=m, p₂₃=i. The active path rates are o,m,i,m,o.

**The separated idle comparisons also follow.** For adjacent pairs write P and R for their odd projectors, S for the odd projector across the two ends of the triple, and T for the turn on P. Expanding T†RT gives (R+S)/2 plus an imaginary commutator of the two swaps. Reversing the turn reverses the commutator. The commutator is alternating under any transposition of the three addresses.

* On 012 reflection exchanging 1 and 2 and fixing 0 sets its expectation to zero. Likewise on 345.
* On the middle link 12, invariance under B gives ⟨T₀₁†P₁₂T₀₁⟩ = ⟨T₂₃P₁₂T₂₃†⟩. Move the other disjoint factors across using stationarity and cancel the 45 turn. The left is (m+o)/2 by the first step. The right has the same average part because p₁₃=o. Thus the commutator on 123 vanishes as well. Reflection handles 234.

Use the [local score](stress_balance.md), twice the end rate at an end, or the active odd rate plus twice the neighbouring idle rate after the isolated active turn at an interior holder. Both origins give the same mirrored profile

    2o, 2o+m, o+m+i, o+m+i, 2o+m, 2o.
    Q = 10o+4m+2i = 24+16u−16r−40h.

The local balance has zero energy flux and sweep-mean pressure o. This is the longitudinal colour contribution with the common electric term subtracted. For the three regional entropy derivatives at the tracial reference subtract its o=m=i=1/3 and use the [same regional weights](six_radii.md#three-regional-responses). With Δ denoting that subtraction,

    H′ⱼ = ln(2) ΔDⱼ / (2400 j),
    D₁ = 9(o+m+i),  D₂ = 87o+66m+45i,  D₃ = 333o+186m+105i.

The receipt records D before subtraction. The derivative concerns a mixture at the common reference. It does not assign an absolute entropy to an arbitrary preparation. Each frequency within ε gives Q within 72ε. Per trial the statistic 24+16[a=b]−16[a=c]−40[b=c] lies between −16 and 40. Only its ensemble mean is the inferred score. The post-measurement preparation may change substantially.

The same three records give the [mean phase of the positive action](stationary_action.md) at the registered sweep,

    ⟨K⟩ = (π/2)(2o+2m+i) = (π/2)(9+2u−8r−8h).

The second equality is substitution. The first requires the continuous phase calculation. A bound ε on each frequency costs at most 9πε on this inferred mean if the stationary hypotheses are exact.

## Independent checks

| Preparation | u | r | h | Q |
|---|---:|---:|---:|---:|
| Sharp 290 followed by the [five layers](central_record.md) | 1/2 | 17/24 | 11/24 | 7/3 |
| Sharp 481 followed by the same settings | 1/3 | 17/24 | 3/8 | 3 |
| Three correlated markers | 1/2 | 5/8 | 3/8 | 7 |
| Uniform three colours | 1/3 | 2/3 | 1/3 | 16/3 |

The three-marker receipt lists the amplitudes divided by √12 in lexicographic order on triples of positions occupied by colour 2 among three of colour 1. Each layer multiplies this vector by −i. Its pair rates are (1/2,1/2,0,1/2,1/2). The calculation compares the inferred profile against the isolated direct tests at both origins. The [diagonal mixture](central_pair.md) hiding a −4/9 change from the pulse test has all p=11/36 and is resolved by this visit.

**A control that fails.** Start a sharp marker at 288 with no preparation. The three central reports give the same frequencies as a uniform word of colour 1. An extrapolation predicts Q=0. The direct score is 2. This launch violates B stationarity. Matching local reports alone cannot certify the premise. Histograms varying by less than a detector threshold also need a bound on the corresponding stationarity defect before extrapolation.

## Alternative using only 290

Read ordinary four-basis repeats at 290 across A and B separately on fresh stationary copies for m and i. In a third setting discard 290's previous colour, replace it by an independent uniform colour immediately before B and measure at 290 after B and again after A. Record the repeat rate t. This alternative supplies a local reset.

After B the colour retained at 2 is half the old 3 and half an independent uniform blank, including correlations with 01. The effective odd rate at the next comparison is therefore 1/6 plus half the odd rate between 1 and the old 3 after the 01 turn. The list reflection exchanging 0 and 3 while fixing 1 kills the commutator on 013. Since p₁₃=o and p₀₃=m, the result is

    3−4t = 1/6 + (o+m)/4.

This gives o with two continuing counts in the reset trial. Omitting the symmetry assumption can leave a directional term in this expression. Give the marker at list entry k amplitude exp(±iπk/3)/√6. The two winds have the same p₀₁=1/12 and p₁₂=1/4. Instead of 1/4, the effective odd rates are 1/4 ± √3/48. The reset test propagates all nine reset branches and both readouts.

## The score without stationarity

**All six holders together can recover the initial profile on arbitrary colour inputs, including changing preparations.** Use the ordinary A,B,A order. On fresh copies stop after 0, 1 or 3 continuing counts. At that stop all six measure in one common random basis, with no earlier measurement. Calculate pⱼₖ(t)=1−2 Pr(equal) on neighbouring pairs. The frequency refers to a comparison across equivalent trials, never to a hidden trajectory. With d=p₀₁+p₄₅ and b=p₁₂+p₃₄, the exact total at the original A start is

    Q_A = 2d(0) + b(0) + d(1) + 2p₂₃(1) + b(3) + 2d(3).

All coefficients are positive. The total weight of the individual rates is 16. If each match frequency is within ε, the score is within 32ε. Comparing to the one-visit estimate therefore tests that prediction to 104ε on this instrument without requiring a norm bound on an unobserved preparation.

**Derivation.** At an inactive link joining j to k the [local balance](stress_balance.md) gives qⱼ(t)=qₖ(t+1)+dⱼ(t)−dₖ(t) where dⱼ is the active odd rate at j or zero at a wait. Use this equality to reach an end. An end score is twice the rate of its adjoining link. Write the first three results and reflect through the path for the other three.

    q₀ = 2p₀₁(0)
    q₁ = p₁₂(0) + 2p₀₁(1)
    q₂ = p₁₂(0)−p₃₄(0) + p₂₃(1)−p₄₅(1) + p₃₄(3)+2p₄₅(3).

For q₂ the successive holders are 2,3,4,5. The last 34 rate is unchanged across the A contact at count 3. Adding the six results gives the total. The earlier entropy formula still uses variations at a specified reference. The fixed-schedule test extends the score, not the phase or pressure formula for stationary preparations.

**Why later comparisons matter.** Start the marker on holders 291 and 481 in the coherent combination (|1⟩±i|3⟩)/√2. Every initial pair match agrees across these two launches. Here are the five adjacent p in path order multiplied by 32.

| Continuing count | Plus | Minus |
|---|---|---|
| 0 | 8, 8, 8, 8, 0 | 8, 8, 8, 8, 0 |
| 1 | 4, 8, 0, 8, 4 | 4, 8, 16, 8, 4 |
| 3 | 5, 10, 4, 2, 9 | 1, 2, 8, 10, 13 |

The stationary extrapolation gives 13/2 on both. The three-stop reading gives **5/2 and 7/2**, agreeing with the direct local score. The [fixed schedule check](test_three_stops.py) verifies the identity in the permutation algebra. The [two-origin check](test_one_visit_balance.py) independently obtains both prospective scores if copies starting at B as well as A are supplied. In that check Q_B is 7/2 and 5/2 on the original launches. Changing the first layer is a change of experiment.

## 2b · What the theorem supplies

The observer comparison determines the previously inferred stationary source profile on the full specified colour sector. The proof uses exactly supplied layer stationarity and the fixed measurements. Nothing in it identifies the regional weights with proper balls, makes Q the source of a metric variation or calibrates its strength. The [area control](area_analyser.md) explains why agreement with a chosen entropy function is insufficient. For clocks and light see the [arrival experiment](../row_27/central_timing.md). No mass in physical units or universal redshift follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.one_visit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_one_visit" "$m.test_one_visit_reset" "$m.test_one_visit_balance" "$m.test_three_stops"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OneVisit.lean
~~~
