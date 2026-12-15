# Does one link per count agree with what reaches the other end?

**A change made at 288 first alters the terminal pass probability at 480 five continuing records later.** The reverse experiment has the same onset. Meanwhile a marked colour's mean position changes by at most 1/√2 links per count. Treating that transport speed as light speed conflicts with the observed arrival on a uniform longitudinal ruler. The arrival is compatible with the [action calibration](steady_strain.md#2b--what-physical-calibration-would-have-to-preserve), subject to a timing test below.

[Exact controls and interval calculation](test_steady_front.py) · [Steady reference](ordered_reference.md) · [Joint changes](six_way.md) · [Outside records](outside_history.md) · [Wave currents](../row_27/cell_current.md)

## 2a · A local choice at one end

Use [Level 4](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The six occupied holders 288–291–290–481–483–480 are numbered 0 to 5. Match the release on fresh copies with fixed exterior and equal-charge colours. Prepare before A on 12 and 34. Let A occur undisturbed. At the next appointment, immediately before B on 01, 23 and 45, one end makes its choice. Both ends count continuing writes including waits.

Choose a common ray P uniformly among the [twelve rays in four bases](one_visit.md). At the sender only, apply exp(±iπP/2). At the opposite end ask for a pass on P after k further visits. Keep every trial. Subtract the minus pass probability from the plus probability at fixed k. Neither end replaces its colour. The receiver learns the sign later by matching trial records. The preparation, common settings, local phase and detector are supplied for this calculated follow-up. The sign is chosen independently of the prepared colours.

For k=0 through 4 the difference is zero on every input. The measured support cannot reach the sender through that many disjoint nearest-neighbour visits. At k=5 the chain B,A,B,A,B permits the response. The reference difference is **−.045564607383789**, enclosed within 10⁻¹³. Changes below are relative to that reference, for either direction unless stated.

| Preparation | Change in signed response at count five |
|---|---:|
| Entire six-way family, absolute coefficient sum ≤1/2048 | magnitude below .000144 |
| Outside-history total fixed, positive arm | +.000102260 |
| Outside-history repeat fixed, positive arm | +.000059047 |
| Outside-history score fixed, positive arm | −.000161892 |

The three outside-history arms use +1/32, with opposite changes at −1/32. Their pressure stays fixed. For each family tested separately the signal magnitude exceeds .0454. Absolute errors .01 per pass probability suffice to separate zero from this response even comparing two stops. Resolving a small change of amplitude requires much higher precision. The two directions on the mirror-odd six-way control change by exactly −19/1024 and +19/1024 per unit amplitude respectively, even though both steady score changes vanish. A change in amplitude alone would be a poor timing measurement.

### One contact as an independent check

At any pair's first active visit, repeat with one member as sender and the other as receiver. For either direction, the difference after one visit is p−1/3, with p the incoming odd rate. The reference values of p are approximately .09140 on the outer links and .24205 elsewhere. For the six-way family every one of these incoming pair rates agrees with the reference. Pulling a B pair back through A uses at most four holders. For the outside-history arms a perturbation of norm at most 1/(32×729) changes a projector probability by at most 1/32. Thus every pair has a nonzero response, including when the directions are reversed. The uniform register is a failure control. Every local unitary leaves it unchanged.

## 1 · What the detector reads

Let H be the receiver projector pulled back through the selected visits. The signed effect is 2i[H,P_sender]. At each step use 2T†HT = H + SHS + i(HS−SH) for swap S. Each term is a ray at one site times a permutation. Moving the sender projector past the permutation leaves a product of two rays. The twelve settings average it to I/3 on one site or (I+Swap)/12 on distinct sites. For a single active link this gives (I−3 Swap)/6, proving the local formula.

At count five, evaluate the resulting invariant effect on the B input of the [certified reference](ordered_reference.md). The common rotations cancel, and the uniform component has zero commutator trace. The test evaluates the five mode projectors by interval arithmetic. For the variations, pull the effect back through the first A. Exact permutation traces give all fifteen six-way slopes with maximum absolute value 169/576, and the three polynomial slopes in the table. A separate calculation uses the actual signed end pulses on every six-way input direction.

### A bound on motion on the very same copies

Choose a fixed colour ray. On separate equivalent trials measure the unconditioned pass frequency at each site. Write N for their sum and X for the sum weighted by site index divided by N, when N is positive. Free visits preserve N. Consider consecutive records after the pulse. On an active pair let P_L and P_R project onto the ray at the left and right site. The change of the contribution to the unnormalized position mean has operator

    J = T† P_R T − P_R,
    J² = (P_L + P_R − 2P_L P_R)/2.

The projector in parentheses selects exactly one pass. The bound on the absolute mean of J is therefore its probability divided by √2. Summing over disjoint pairs gives **|ΔX| ≤ 1/√2**. An eigenvector on the single-pass subspace attains the one-visit limit. This uses the actual finite register, allows arbitrary correlations and requires no continued measurement. The bound applies to each arm separately. A signed difference of arm probabilities need not behave as a positive distribution.

For a turn cos θ I + i sin θ Swap, the corresponding bound is |sin θ|. Replacing half transfer by a full swap would allow unit displacement. The [independent angle test](contact_angles.md) and [wall comparison](steady_strain.md#1--why-the-wall-and-locality-select-half-transfer) specify their respective angle hypotheses. The measured interior wave currents also satisfy this bound. From the [repeating interior dispersion](../row_27/dispersion_survey.md), v²=(1+cos k)/(3+cos k) ≤ 1/2 in cells per sweep, numerically the same as links per count. A branch derivative requires the repeated interior description. The bound on X does not.

## 2b · How this tests a common calibration

Test a static longitudinal interpretation with the same duration T per count, unit light speed and link length D. Allow arbitrary fixed clock offsets between holders. Suppose the endpoint comparison requires at least 5D of causal travel time, either from an independent endpoint distance or because the influence must traverse those five physical lengths. The matched trials must share the same offsets and the phase choice must first act at the stated appointment. Assume each launch and detection is within ηT of its assigned local time.

In one direction the elapsed time is at most 5T plus the difference of clock offsets plus 2ηT. The reverse trial has the opposite offset. Adding gives

    D/T ≤ 1 + 2η/5.

Even η=1 gives 7/5, strictly below √2. Making any measured marked-colour mean speed or this wave group speed equal to light speed would require D/T ≥ √2. The adjacent comparisons give D/T ≤ 1+2η without an additive five-link ruler. With exact event times and D/T=1 every adjacent inequality in both directions must be saturated. The offsets then agree in this reduction and no positive handoff delay is available. An independently demonstrated delay or a smaller speed limit would matter to this interpretation.

These are conditional checks of the uniform clock, longitudinal ruler and common physical stress. The records alone supply no lower bound forcing D/T=1, no identification of this colour signal with light, and no transverse geometry. Different clock rates or shortcuts in the inferred space require their own comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_front"
~~~
