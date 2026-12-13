# Can the two pairs vary independently at a common volume?

**Yes if both complete pair records determine the same volume on the allowed preparations.** In that case the volume can depend only on their shared holder. Two independent variations keep that holder's entire colour distribution fixed. They change the entropy of either pair separately. A tagged pulse measures both responses without measuring the pair signs.

On the simulated Level 1 path the pulse arrives after the same two or three counts throughout. Its first arrival **probability** changes. A proposed area depending only on these arrival times, local clock marks and the unchanged charge readings cannot balance the entropy change. No identification of either pair with a proper ball is established here.

[Pulse experiment](volume_response.py) · [Predicted frequencies](volume_response.json) · [Checks](test_volume_response.py) · [Reference and contact action](area_action.md) · [Regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016)

## Compare the two ends

Use the same preparation and registered exchange as in [the pair comparison](area_action.md#which-comparison-is-stationary). In order 0, 16, 12 each holder carries one colour, each with charge +1 in thirds. A lower at 3 balances them. A visits 16–12 first and B visits 0–16 second, then repeat. Count continuing records from the agreed release, including waits. The electric phase is common to all arms. All frequencies here are follow-up predictions on the deposited wiring.

Take fresh copies at every setting and stop. At launch the sender exchanges its colour with a supplied stock of equal charge. A matched control uses a uniform draw. The tag arm uses a chosen ray X. Leave the removed stock outside the comparison and retain no information about its colour. The receiver asks whether its terminal colour matches X. No intermediate observation is made. This local reset is a deliberate intervention on the sender. It leaves the other two holders' joint probabilities intact. The resulting three-holder input can leave the reference support. Use these copies to infer a response of the original pair. Do not apply the fixed-volume theorem to the reset copies.

Average over the three ordinary colour rays and the nine with components

    exp(2πi (a k² + b k) / 3) / √3,    a,b,k = 0,1,2.

The basis rotations, source replacement and matching of the two ends are supplied. For the rotation-invariant family below any one ray suffices. The average covers arbitrary inputs. With p the odd probability **before** the pulse, define C as 3/2 times the difference between the tag and control match probabilities. The factor normalizes the sent difference 1 − 1/3.

| Sender | Receiver | Pair measured | First receiver count with a difference | C at that count |
|---|---|---|---:|---:|
| 12 | 0 | B | 2 | (1 + 3p_B)/8 |
| 0 | 12 | A | 3 | (1 + 3p_A)/8 |

At launch and all earlier counts the difference is zero. Disabling either contact makes it zero throughout the test. The contrast at arrival lies between 1/8 and 1/2 for every input, so the indicated onset cannot move under a change of the pair preparation. This is an ensemble comparison. Individual shots can miss.

At the reference p = 4/13 the receiver's control and tag rates are 1/3 and 77/156. Then C = 25/104. Erasing correlations by replacing the three colours with independent uniform draws leaves all local colour probabilities and both delays unchanged but gives C = 1/4. The pulse distinguishes those releases.

### Why the receiver reads the other pair

For the forward experiment order the holders as receiver, relay, sender. Write S for the swap of receiver and relay, O = (I−S)/2. The averaged comparison depends at most quadratically on X. The twelve projectors sum to 4I and their tensor squares sum to I+S, by summing the three roots of unity. Thus this average agrees with a uniform common colour rotation through degree two. The contacts commute with those rotations, so one can first average the receiver-relay pair over common rotations. Its probabilities are then represented by

    ρ = (1−p)(I−O)/6 + p O/3 = α I + β S,     β = (1−3p)/12.

Write D = X−I/3. The first contact (I+i swap)/√2, up to phase, transfers the difference to the receiver-relay pair as

    Δ = [(I/3) ⊗ D + i[I ⊗ D, ρ]] / 2.

The second contact followed by ignoring the relay sends this to (1/4−3β/2)D at the receiver. Taking the match difference and normalizing gives the table. In the reverse test the first A visit acts on the intact pair before the signal touches it. This preserves its odd probability. The next two visits give the same calculation in reverse order. The [tests](test_volume_response.py) independently propagate the twelve terminal effects back through the permutations and check the full nine-by-nine response operator in each direction.

## Which simultaneous changes are possible?

Let P exclude the single alternating triple, R = P/26. At R admit arbitrary sufficiently small Hermitian changes within P at trace one. Denote the two pair reductions by σ_A and σ_B. Their shared one-holder reduction at 16 must agree. **This is the only local restriction.** There are 80 + 80 − 8 = 152 real directions.

To prove this, an extra linear restriction would give pair operators X,Y with

    P (I ⊗ X + Y ⊗ I) P = 0.

The middle sum has rank at most two because deleting the alternating row and column makes it zero. Any off-diagonal block between two different basis colours at 0 comes entirely from Y and is a matrix tensored with the three-dimensional identity at 12. Such a block has rank at least three unless zero. This holds in every basis at 0, so Y acts only on 16. The same argument at 12 leaves X acting only on 16. The two actions on 16 must cancel by the rank bound. These are exactly the nine shared matrix entries before fixing the trace. Constants are absorbed by subtracting a multiple of the identity. An independent integer calculation finds rank 153 modulo 101 before normalization.

The linear reduction therefore has a right inverse on compatible changes. R is strictly positive on P, so sufficiently small changes of either sign lift to actual preparations. This proves coverage on the supplied comparison space. It does not show that all those preparations form physically admissible spacetime variations.

**Shared-volume test.** Suppose two readers of the *same scalar* give V_A(σ_A) = V_B(σ_B) throughout this neighbourhood. Hold B fixed and change A arbitrarily at fixed 16. All such changes lift, so V_A is constant on that family. Interchanging A and B proves that locally the common value factors through the single record at 16. This is an exact local statement, even for nonlinear readers. It does not equate the volumes of two different regions merely because they overlap.

This restriction concerns a volume available from either single pair reduction. Equal one-time marginals on undisturbed copies need not imply equal histories under interventions. On the invariant paths below, holder 16 records a colour at release and measures again immediately after A. Given the first colour, the chance that its neighbour also has that colour is (1−p_A)/2 by the symmetric sector weight. Partial exchange gives a repeat probability (3−p_A)/4. Each initial colour has probability 1/3, so the same repeat rate holds with all trials counted.

### Two paths with unchanged local clocks and colours

Extend each O to the triple with the identity on its spectator. Prepare

    X_j = P O_j P − 8 R,
    D_A = (12 X_A + X_B)/66,   D_B = (X_A + 12 X_B)/66,
    R(u,v) = R + u D_A + v D_B.

The two-by-two matrix tr(O_i X_j) has diagonal 72/13 and off-diagonal −6/13. Hence the odd probabilities change by exactly (u,v). Both directions have trace zero, lie in P and have operator norm at most 3/22 from ‖X_j‖ ≤ 9/13. Thus |u|+|v| < 11/39 suffices for positivity on P. The family commutes with every common colour rotation. Each holder alone therefore sees I/3, in every basis, even after any sequence of the undisturbed registered contacts. The charge, wiring and contact marks agree. For a shared volume as above these are two-sided constant-volume paths.

At u = ±1/52, v = 0, the tag rates at 12 differ by **1/104** and those at 0 coincide. Interchanging u and v interchanges the responses. An error of .001 on each raw mean permits at most .004 error in the difference of the two tag-minus-control readings. This resolves 1/104 including adverse errors on both controls if the budget includes rotations, timing, preparation and modelling. These are required precisions.

**Two local comparisons at 16 recover both changes.** Call the repeat rate across A r_A. On separate copies leave A undisturbed, then measure immediately before and after B to get r_B. The odd probability on 0–12 shifts by −(u+v)/11 from the same trace calculation. After A, the odd probability on B is its average with the original B probability, since the commutator term has zero mean on these real preparations. Thus with r₀ = (3−4/13)/4,

    r_A = r₀ − u/4,             r_B = r₀ + (u−10v)/88,
    u = 4(r₀−r_A),             v = [u−88(r_B−r₀)]/10.

Increasing u alone lowers the first repeat rate and raises the second. These deliberate measurements alter the flight. A volume reader using such histories falls outside the single-time restriction above.

## What this requires of a spacetime action

On the nine resolved channels of either pair the [entropy calculation](area_action.md#what-an-area-reader-must-establish) gives at R, for every admitted direction,

    dS_j = ln(9/8) dp_j = (8/3) ln(9/8) dC_j.

On the invariant paths the actual nine probabilities give S(p) = −p ln(p/3) − (1−p) ln((1−p)/6). On other paths the pulse determines the first derivative at R only. The [earlier order transfer](area_action.md#from-the-two-readings-to-a-contact-action) matches the two pulse contrasts of the positive B change but gives different pair entropy away from R.

If these are the regional probabilities and the [saturated ceiling theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) applies separately to both area surveys on the same fixed-volume paths, it requires

    η dA_j = −(8/3) ln(9/8) dC_j ≈ −0.3140880951 dC_j.

The matrix of the two area responses to (u,v) must be diagonal with diagonal −ln(9/8)/η. A single common area response for both would fail. A response based only on the unchanged one-holder probabilities, contact marks, first arrival counts and electric readings would also fail. The weighted completions from the earlier experiment satisfy the slope in nats. Their identification with independently measured proper area is still open.

The prediction can also be made at finite amplitude **if** the same upper bound holds out to 1/52 and is saturated at zero. Raising p from 16/52 to 17/52 increases the measured entropy by .0014066377 nats. Then η times the area change must be at most −.0014066377 nats to the precision shown. This test needs the stated interval, beyond stationarity at a point.

More generally, if a single common volume has any differential on the two paths, its kernel retains at least one unit direction (u,v). If that direction lifts to a constant-volume path, a blind area response leaves at least one entropy residual of magnitude ≥ ln(9/8)/√2 per unit variation. A zero derivative alone need not lift at a singular volume level. If instead each ball has its own volume depending on its own p_j, both constant-volume restrictions can remove both variations. The obstruction then need not apply.

The pulse measures the material response in matched counts. Its amplitude is not a proper area calibration. To infer a spacetime action one still needs the regional dictionary, physical volume and area measurements or their proved equivalents, independently calibrated η, the same conserved material stress and the [ten-direction geometric comparison](../../research/observer_clock/ACTION.md#4-what-a-spacetime-action-would-require). The contact phase gain, bridge work convention and η remain separate.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt checks the deposited [source comparison](area_action.json). Add `--mounted` to the first Python command to verify the mounted release.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.volume_response"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_volume_response" "$p.test_area_action"
~~~
