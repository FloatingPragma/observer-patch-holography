# Three independent source readings at one receiver

**Observer 288 can separate three changes that no single colour histogram detects.** Three senders suffice for the specified preparations. The fourth sender at 480 tests the interpretation. [A control with four correlated colours](fourth_signal.md) shows why that check matters.

[Readings](six_radii.json) · [Calculation](six_radii.py) · [Native and local checks](test_six_radii.py) · [Finite algebra in Lean](SixRadii.lean) · [Optical test](../row_27/six_beams.md)

## 2a · From five participants to six

The five-holder [stationary theorem](stationary_pair.md) restricts every linearized rest moment in that experiment to two contact means. Repeating the same measurements more accurately cannot separate three independent changes. Let 288, previously a spectator in the [balanced Level 4 preparation](shared_relays.md), participate as well. This is a different experiment on the registered rule.

Use release `20261203-electric-seams-v1`, seed 2026120113, Level 4 manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The receipt pins the run index and archive. These are simulated follow-ups. Keep the lower charges at 401 and 494 and the same exterior.

    index       0    1    2    3    4    5
    holder     288  291  290  481  483  480
    priority      22   21   24    1    2
    field          1    2    3    4   −1

All five contacts are bridges. A serves 12 and 34, B serves 01, 23, 45. Everyone counts the two continuing records including waits. The electric contribution is common. Supply five instances of colour 1 and one of colour 2. Write |j⟩ for the latter at j.

### Preparation and null controls

Choose a starting index uniformly on the cyclic **preparation list** 0,1,3,5,4,2. Pair it with the entry k places ahead. Prepare (|j⟩−|l⟩)/√2 on that pair without keeping the choice. Use k=1,2,3 for outer, middle and inner. There is no extra contact at the end of the guide. Reverse the relative sign for the even inner control. Recording the position and ignoring its value gives the dephased control I/6 on this marker space.

Each preparation is stationary through A and B individually. In the marker space a matching acts by (I+iS)/(1+i), with S the permutation exchanging all its active pairs and fixing waits. Each S reflects the six-entry list. It preserves the uniform ensemble of pairs at any of the three separations. The position probability remains **1/6 at every holder** and all single-holder colour statistics agree, on every undisturbed stop.

On fresh copies measure the [leader's four-basis colour repeat](live_source.md) on each active pair and put p = 3−4 Pr(repeat). The three changes relative to the dephased control are o on 01 and 45, m on 12 and 34, i on 23. In the marker basis the link's odd projector is half the outer product of the difference of its two address vectors. A chosen off-diagonal entry is −1/12 for k=1 or 2, and −1/6 for k=3. Thus the three changes are individually selectable.

### Read the changes remotely

On separate unobserved copies 290, 481, 483 and 480 send to 288 in different trials. Replace the sender with a test ray drawn uniformly from the twelve common rays, or with the uniform blank. Start immediately before its first contact toward 288, at age zero or one. Keep every other contact live. Ask 288 for a match on its own clock after 2, 3, 4 or 5 further records respectively. One record sooner every contrast is zero. This checks the propagation delay of the test. The number of contacts is not yet a proper distance.

| Preparation | (o, m, i) | 290 | 481 | 483 | 480, held out |
|---|---|---:|---:|---:|---:|
| Dephased | (0,0,0) | .458333 | .354167 | .312500 | .302083 |
| Outer | (1/12,0,0) | .479167 | .369792 | .316406 | .298503 |
| Middle | (0,1/12,0) | .458333 | .369792 | .320313 | .304688 |
| Inner | (0,0,1/6) | .458333 | .354167 | .330729 | .304036 |
| Even inner | (0,0,−1/6) | .458333 | .354167 | .294271 | .300130 |

The columns give tag hit probabilities. The blank gives 1/3. Define C = 3(tag−blank)/2 and let a,b,c,d be the changes in C down the four paths relative to the dephased arm. For these preparations and their linear combinations the registered contacts give

    512 (a,b,c,d)ᵀ = [192   0   0] (o,m,i)ᵀ
                     [144 144   0]
                     [ 36  72  84]
                     [−33  24   9].

The first three diagonals are nonzero. In particular **336d = −93a + 38b + 36c**. This predicts the last sender's result without a fitted gain. At absolute error ε per raw rate in either arm, the error on the predicted d is at most 6ε·167/336, plus 6ε on its direct measurement. Here the fourth reading tests the preparation class. In the [extended comparison](fourth_signal.md) it measures one more unknown.

**Calculation.** Evolve each possible input colour α on a replaced sender and retain all outputs. Let Uβα map the old environment to the remainder when 288 receives β. Put K=Σα Uαα. Averaging the ray test using the twelve-ray second moment (I+swap)/12 gives hit effect (3I+K†K)/12. The blank averages to I/3. Pull back (K†K−I)/8 through the discarded sender, including deletion of cross terms between different old sender colours. The exact dyadic test compares all three columns above. A separate calculation propagates each ray through both live matchings. The receipt's diagonal entries are identity calibration, not transmissions.

## Three regional responses

The [local balance](stress_balance.md) gives zero energy flux. The sweep-mean longitudinal pressure changes by o everywhere. From end to centre the three energy changes, mirrored across 23, are

    2o,    2o+m,    o+m+i.

For example the inner intervention changes only the central pair. Any test confined to the three holders of either half at a single stop has the same distribution as for the dephased control. Tracing out the other half removes every added coherence. Joint comparisons across the two halves can distinguish the preparations. The site response does not establish spatial support of every correlation.

Use the [same local instrument and 2400 settings](contact_tensor.md) with a new reference, the six independent uniform colours I/729. For each trial take the entropy derivative toward that preparation **less** the derivative toward the dephased control, with no launch label. Equivalently use the straight tangent between those preparations at I/729. The reference is faithful. Give the six sites trial coordinates x = −5/2,…,5/2 in steps of one and radii j=1,2,3. For each site allocate 24(j²−x²)₊/j settings per unit coefficient of its local score. Use twice the end sign at each end. At each interior holder use its active sign plus twice the adjacent idle sign after the isolated active turn. Fill the rest with deterministic skips. Keep the setting, initial leader colour and change bit.

All reference pairs are uniform even after an analyser. The reference odds of repeat versus change are 2:1 for every initial colour. Thus the entropy slope per used setting is ln(2) times the change in p divided by four. The test obtains it separately from every basis and leader report. Writing Dⱼ = 2400 j Hⱼ′/ln(2), this gives

    (D₁,D₂,D₃)ᵀ = [  9   9   9] (o,m,i)ᵀ
                   [ 87  66  45]
                   [333 186 105].

The determinant is −12474. Three independent changes in these readings survive **before** assigning a length or a gravitational constant. The radii and spatial weighting are supplied. A proper-volume and area measurement must still establish that these are the correct regions.

## 2b · What gravity would predict

On the inner arm 288 sees a=b=0, c=7/256 and predicts d=3/1024. The three D values are 3/2, 15/2 and 35/2. The [finite calculation](SixRadii.lean) gives the two shell means 2(D₂−D₁)/3 = 2(D₃−D₂)/5 = 4. The even control reverses both. The middle arm instead gives 19/6 and 4. These are first variations.

Suppose the [proper-ball, stress and ordinary calibration premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) hold for this same instrument and assignment, including fixed-volume stationarity and the same radial response as in the [two-shell argument](../row_27/equal_shells.md). Use length L per link in the flat reference, positive area coefficient η and κ = ln(2)/(2400·8πηL²). Then the required **fractional area slopes** at fixed proper volume are −2κ Dⱼ/j³. On the inner arm the ratios to the first slope are **1, 5/8, 35/81**. This is a test for a separate spatial survey. The weights in the entropy calculation cannot measure those areas.

Require that the enclosed mass response be continuous and nondecreasing on [1,3] in area-radius units x=r/L, and that pressure on this interval respond linearly to the same six sweep-mean pressures without omitted terms. Then the equal means force mass response 4 throughout, and the unchanged pressures imply zero pressure response. The [finite mean argument](../row_27/EqualShells.lean) and [exterior ray comparison](../row_27/exterior.md) now apply conditionally.

* At the reference radii of 291 and 288, x=3/2 and 5/2, a free probe would have initial inward acceleration slope 4κ/(Lx²). The nearer station's slope would be 25/9 times the farther one's.
* Hold the stations at their reference area radii during the timing comparison. 291 sends two outward pulses at sine 1/2. At 288 the slope of log received spacing over emitted spacing is (16/15)κ. For the same ray the bend slope in radians is (32/3)(√.91−√.75)κ, about .937747κ. This uses a swept-angle and bearing measurement in addition to the two clocks.

These predictions require an independently calibrated geometry and source. [Direct colour strength fails an optical test](../row_27/six_beams.md). The common proper ruler, ordinary coupling, support, monotonicity and optical propagation in that geometry remain open. No gravity or mass grade follows from the three independent source measurements alone.

### Resolution on the interior of the two shells

For the full inner versus dephased comparison allow any of the [additional permutation-invariant changes](fourth_signal.md). Use that four-path inverse and let a,b,c,d be the contrast differences measured by 288. The two normalized mass means U,V then obey

    U = 52o + 38m + 24i,     V = 492o/5 + 48m + 24i,
    V−U = 1456a/15 + 320b/9.

The last two paths drop out of the difference even in the larger class. This is a useful separate test of the radial profile. If nominal readings equal the inner trial and each raw hit has absolute error at most .000005, each contrast difference has error at most .00003. The sums of the absolute coefficients on a,b,c,d for U, V and V−U are below 331, 464 and 133 respectively.

Keep the stated geometric moment and monotonicity hypotheses exact. On [1.5,2.5] the normalized enclosed response M then satisfies

    U − (7/5)(V−U) ≤ M ≤ V + (9/11)(V−U),
    3.984 < M < 4.018.

Indeed the inner weighted mean over [1,2] takes 5/12 of its weight from [1,1.5], and the outer one over [2,3] takes 11/20 from [2.5,3]. Bound the rest of the first by V and the rest of the second below by U. This budget concerns the mass term alone. With zero pressure and the other hypotheses exact, replacing 4 by the two bounds encloses the inward, clock and bend coefficients because their mass kernels on this interval are positive. An uncalibrated pressure, ray, region or clock is outside this error bound.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.six_radii"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_six_radii"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SixRadii.lean
~~~
