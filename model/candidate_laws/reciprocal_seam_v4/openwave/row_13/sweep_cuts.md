# Which conserved readings could distinguish a compact launch from two fragments?

**On the signed ten, a single endpoint question suffices to rule out a whole class of detectors.** Ask whether holder 1557806156 reads charge +1/3. A fixed reading conserved after each complete sweep and jointly measurable with this sharp yes/no question gives exactly the same distribution on the six compact launches, the sixteen separated controls and every normalized superposition of those 22 inputs. The same holds using 1557806862 instead. Neither endpoint needs to stay empty.

This constrains a proposed binding price, charge identifier or mass measurement for [13](README.md), [14](../row_14/README.md) and [15](../row_15/README.md). For example, a conserved observable supported strictly away from even one end commutes with that end's charge test. It cannot distinguish the preparations. A conserved reading that **does** distinguish them must allow interference across both endpoint questions. A charge profile on separate copies is still possible. The theorem does not require a physical mass to commute with charge at one location.

[Path checks](sweep_cuts.py) · [Numerical controls](sweep_cuts.json) · [Independent terminal calculation](test_sweep_cuts.py) · [The neutral comparison K](../row_15/companion_shift.md) · [Gaps and reassembly](rank_gap.md)

## Domain and observations

Use the [signed ten with two moving vacancies](escape.md#one-launch-and-one-release), Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated comparisons on archived wiring. Keep the fixed zero exterior, parked faces and the full twelve-holder order. Stop fresh trials at matched multiples of four continuing counts, including waits. The left indices of the visited bonds in order are (8,4,0), (9,3,7,1), (6,10,2), (5). Each bond acts once per sweep U. Write C for any of the six colours with charge +1 in thirds, N for a neutral seat (two uppers and two vacancies), L for either lower at −3. Here N denotes a seat, distinct from the neutral launch class.

Work on the 415,800-dimensional sector with the five signed colour directions closed under the swaps. For any outcome effect X assume

* U†XU = X on this whole sector, allowing the reading to vary within a sweep.
* X commutes with the sharp C test at one end. Joint measurability implies this because each positive subeffect of a projector is supported in that projector.

Apply the proof to every outcome, or to a conserved mean alone for a result about the mean alone. Conservation only in the six input averages would be weaker. The use of U† below is an algebraic consequence of the first hypothesis and unitarity. No reverse clock or intermediate observation is required.

## 1. An end determines the binary blocks

Group the layouts by the C versus other bit at each seat, with no distinction yet between N and L. At each bond the change in the **number of C reports to its left**, including the left endpoint of that bond, can occur only during its one visit. The initial and final binary layouts therefore determine whether a C crossed each bond and in which direction. This statement concerns projections on the input and output. No intermediate measurement is inserted.

For a compatible specified sequence of binary transfers each local factor on the internal alternatives is invertible between its two binary spaces. Two equal bits allow their full unitary, including any N,L motion. On opposite bits a specified stay is diagonal and a transfer is a permutation times a diagonal, with every coefficient nonzero. Indeed the [registered probability](../../SPEC.md#the-local-comparison) of an unlike-charge hop is between .48 and .5 inclusive. Both adjacent cut values are in [−6,6], so |d| ≤ 1/6. Use sin(w)/w ≥ 1−w²/6 for the lower bound and monotonicity from w = π/4 for the upper. The reverse order with inverse gates has the same nonvanishing property. Idle phases pose no restriction.

Suppose X commutes with all binary prefix projectors through seat i, starting with i = 0. Fix one such prefix with projector P. Choose V = U or U† so bond i acts before i+1. For the output projector Q keep the earlier bits and flip bit i. All earlier prefix cuts have unchanged C counts, so those bonds cannot transfer a C. Bond i must cross, and sees the *initial* bit at i+1. Thus

    P V† Q V P

has support exactly on the extension with bit i+1 opposite to bit i. On that extension the constrained factors above are injective. Unrestricted bonds farther right are unitary and cannot change bit i+1 before the crossing. On the other extension the product vanishes. Since X commutes with this effect it commutes with its support projector. Subtraction from P gives the other extension. Induction determines all bits through site 10 and the total fixes site 11. Reflection gives the argument from the other end.

## 2. Resolve the hidden charges in one alternating layout

Use r = C B₁ C B₂ … C B₆ where each B is N or L. Among the fifteen assignments choose the two lower ranks. Within each assignment there are six orders of the two uppers among the four neutral seats and five colour directions.

For the first j contacts in a serialization of the sweep require that their final prefix C counts equal their initial ones. Later bonds cannot change those counts. All j must have stayed in the alternating layout. Consequently the pulled-back effect restricted to r is diagonal, with eigenvalues the products of the first j stay probabilities. X commutes with all these products. Consecutive ratios exist and isolate each stay probability. At C,N the change in squared electric reading on transfer is odd. At C,L it is even. Strict decrease of sin(w)/w distinguishes the magnitudes, so all fifteen assignments separate. X on r is block diagonal in them. With the electric detuning removed this particular comparison would be identical for all assignments.

A shorter numerical control uses final prefix counts on just four bonds. Prepare the alternating layout with a specified lower placement. Require no change at 8 or 0 and a crossing at 4 and 9. The crossing at 4 leaves the incident seats and cut at 9 unaffected. The fifteen rates differ pairwise by more than .00000419. Absolute errors below .000002 per probability suffice on this comparison. The [independent calculation](test_sweep_cuts.py) sums all final charge patterns from direct two-word exponentials. The proof uses the exact products, without relying on this numerical separation.

## 3. The internal rotations are forced into the comparison

For j = 1,…,5 exchange Bⱼ with Cⱼ₊₁ in r to form binary layout y. The only equal-bit contacts in y are Cⱼ Cⱼ₊₁ and Bⱼ Bⱼ₊₁. Choose V = U or U† so the bond of the latter pair is serviced **before** the selected hop. Write Wₐᵦ for the block of V from binary layout b to a. The binary projections give Xₐ Wₐᵦ = Wₐᵦ Xᵦ.

* Wᵧᵣ preserves the ordered B assignments. The future B,B bond has already acted on unlike bits when the hop occurs. Within each assignment Wᵧᵣ is a nonzero scalar times either identity or the C,C rotation R. It is invertible, so Xᵧ also separates the fifteen assignments.
* Take Bⱼ and Bⱼ₊₁ unequal. The diagonal block of Wᵧᵧ in that assignment is a nonzero scalar times R. Hence Xᵧ there commutes with R and equals the corresponding Xᵣ by Wᵧᵣ. The off-diagonal block interchanging N and L is again a nonzero scalar times R. It makes the two Xᵣ blocks equal. This holds for every adjacent unlike swap, connecting all fifteen assignments. An unequal choice exists for every j, so their common Xᵣ commutes with all five adjacent colour transpositions. R has distinct eigenvalues on the two signs of the swap, also in the inverse order.
* Take Bⱼ and Bⱼ₊₁ both neutral. The corresponding Wᵧᵧ block is a scalar times R and the neutral rotation. The known colour commutation cancels R, leaving commutation with that neutral swap. The assignments cover all three adjacent neutral ranks.

By the [exact colour and neutral calculation](../row_15/test_companion_shift.py), the only such operators on r are polynomials of degree at most two in the mean K of the six neutral transpositions. The same K, defined by neutral ranks, commutes with every visit on all layouts. Subtract that polynomial from X. The remainder vanishes at r. A block for any one adjacent unlike-bit hop with no other binary change is invertible by step 1. It propagates this zero to every binary layout by connectivity. This proves both necessity and sufficiency.

**Cross-check with full charge resolution.** With all charge projectors available the proof shortens. Starting at CNCNCNCNCLCL, the three paths of unlike swaps [0,2], [7,5], [8,10,6,4,2] isolate every adjacent C or N rank pair. Each intermediate layout has at most one such pair. Its unchanged-layout sweep forces commutation with the corresponding rotation. A single-hop block then transfers equality of the two X blocks, as its before and after rotations already commute at their respective layouts. These paths are checked in the receipt.

## 4. A test that can fail

The [178 distinct charge layouts](../row_15/companion_shift.md#which-conserved-readings-does-this-exhaust) of the 22 preparations each contain a single neutral ordering. Every such ordering gives weights (1/3, 1/2, 1/6) on K = (0, 1/3, 1). Cross terms between different layouts vanish. Thus all 22 inputs and their entire span agree on X. The [companion sign control](../row_15/companion_shift.md#change-only-the-companion-preparation) creates two neutral orderings in one layout and gives different conserved answers.

Two converse controls show why both hypotheses matter.

* Asking whether the last occupied holder reads −1 in units of e is compatible with the endpoint. At release every neutral launch answers no and every positive launch yes. After four counts, minority A gives yes probabilities .174417 and .500260 respectively. This answer changes during free evolution.
* The second [one-sweep interference port](../row_15/phase_price.md#what-the-holders-can-compare) measures (I + Im U)/2, conserved exactly. Its yes probabilities are .420253 on the neutral A launch and .512761 on the first split. The theorem entails that this detector cannot be measured jointly with the sharp C query at either endpoint. It needs a coherent reference.

The control differences survive .01 absolute error per rate. The algebra concerns exact compatibility and stationarity. It supplies no stability constant for near-commutation. A different inventory, a changed observer aperture, a clock-dependent detector, a nonconserved partial energy or an additional radiation channel would each require its own argument. In particular this result does not exclude a bound mode with spatial tails.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -W error -m "$p.row_13.sweep_cuts" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.row_13.test_sweep_cuts" "$p.row_15.test_companion_shift"
~~~
