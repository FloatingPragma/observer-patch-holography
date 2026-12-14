# Does the reply still arrive with five holders exchanging?

**Yes, after five continuing records in all six directions on the shared preparations.** For an arbitrary input, let the responder wait one visit after its hit before inserting the reply. This keeps the first return at five and guarantees a contrast of at least **1/384**. With immediate insertion four of the six comparisons can vanish.

[Four raw rates for each trial](live_echo.json) · [Calculation](live_echo.py) · [Independent tests](test_live_echo.py) · [Shared preparations](overlap_reference.md) · [Three-holder protocol](both_replies.md)

## 2a · Keep all four contacts active

Use the Level 1 path 12–16–0–4–8, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are prepared simulations. Level 1 uses an extension with two links on cycles in the held graph. The [verified Level 4 path](shared_relays.md) implements the same calculation entirely on graph bridges. The archived priorities 6,25,24,27 give A on links one and three, B on two and four. Repeat AB under the [registered rule](../../SPEC.md#the-local-comparison). Each of the five has one ordinary colour. Hold faces and exterior fixed. All five charges are equal, so the electric phase is common. One possible balanced exterior is in the receipt. It places a colour at 1 and negative lowers at 3 and 11. It is immaterial to these differences.

On each consecutive triple test both directions. In each trial the sender starts immediately before its first appointment with the middle holder, at release for A and after one undisturbed A for B. Count **elapsed** records from that launch, using the supplied alignment. Keep all five live during each wait.

* Replace the sender's colour with X or the uniform blank. At elapsed two, test for X at the far endpoint. On a hit only, replace that endpoint's colour with Y or blank, either immediately or one visit later. X and Y are independent and uniform over the [same twelve rays](../row_27/return_time.md).
* At the sender test for Y on fresh terminal copies. Record the probability of hit **and** final match per original attempt. Take the reply-tag minus reply-blank difference for a tagged launch, then subtract the same difference for a blank launch. Misses cancel. No middle holder reads a colour.
* A reply cannot influence the sender through elapsed four. At the third visit the responder has no contact toward the sender. The return uses visits four and five. Even a recorded hit and entangled inputs cannot change a remote marginal by a local trace-preserving reply operation outside this reach. The comparison holds the hit record fixed when changing the reply.

| Sender → responder | Reference now | Uniform now | Reference after one wait | Uniform after one wait |
|---|---:|---:|---:|---:|
| 12→0 or 8→0 | .019006 | .021735 | .029695 | .038862 |
| 16→4 or 4→16 | .014763 | .012712 | .019253 | .022436 |
| 0→12 or 0→8 | .019229 | .026935 | .019229 | .026935 |

Each entry uses the [five-holder construction](overlap_reference.md) at launch, including the effect of the first A when required. The launch-only control with identical initial triples also gives all six onsets. In the receipt the three tables are reference, uniform and launch-only. Divide by 10¹². Rows select launch blank or tag and columns select reply blank or tag, in that order. Every double difference exceeds .0127. At .0001 absolute error per rate the error is at most .0004. On the middle triple even the **sign of the change** between reference and uniform reverses with the insertion appointment. Matching the triples before intervention cannot replace the propagation test.

## A sharp guarantee without a specified background

For a single contact the launch-tag minus blank match probability is exactly 1/3 at the next record, in either direction. The blank rate is 1/3. For the two-contact forward leg the difference at elapsed two is between 1/12 and 1/3. Earlier differences vanish by reach. These bounds allow arbitrary initial correlations of the five colour holders, independent of settings.

The following calculation certifies the return. Write S for the swap. Each visit applies two factors I+iS, with denominator two in amplitude and a common phase. Replace a sender i and test for a hit at j with effect H on the other four sites. Pull back through the unnormalized visits, writing

    A_cd = U† ( |c⟩⟨d| at j ⊗ H ) U.

The settings satisfy Σ X⊗X = I+S, by summing the computational basis and the three quadratic phase bases. In the latter sum a term survives only if its two index pairs have the same sum and sum of squares modulo three, so they agree up to order. The computational basis supplies the second copy on equal indices. Thus the tag-minus-blank effect on the four holders remaining after replacement is

    [3 Σ_cd (A_cd)_{c,d} − Σ_ac (A_cc)_{a,a}] / (36 · 4ⁿ),

where the blocks are at i and n is the number of visits. The blank numerator alone is four times the second sum. With H equal to identity the direct numerator is 48I. The two-visit numerator satisfies (M−48I)(M−192I)=0.

Apply the formula first to the return. For an immediate reply the resulting effect omits the responder because its colour was replaced. For one wait, insert identity there and pull back through that extra visit. The newly retained effect is still identity on the responder times an effect on the others. The code checks all nine blocks. Physically any contact of the responder during that wait goes outwards and the partner cannot influence the returning test in time. The hit projector therefore enters just once. Apply the formula to the forward leg with this remaining effect as H.

The resulting Hermitian integer numerator has denominator 36² · 4⁵ = 1,327,104. The replay subtracts 3456I and certifies positive semidefiniteness for all six one-wait tests and for both immediate tests in which 0 sends first. It checks fixed colour totals, replaces each complex block by its real form and takes exact integer Schur complements with positive pivots. A zero pivot requires a zero row. Before this step the additions and quarter turns have integer components bounded by the denominator, exactly representable in binary64. On the middle triple equal initial colours attain 3456, proving sharpness. The tests independently evolve the twelve-by-twelve actual settings, including the hit projection, and compare the gates to native sector evolution.

**Failure control.** Give the four sites other than the sender, in path order, (1122 − 2i·1212)/√5 when 12 sends to 0, or 1212 when 16 sends to 4. The words denote colour basis vectors. Reverse the site order for their reflected trials. At immediate insertion the respective contrasts are −73/30720 and −5/2304. Four identical colours instead give 3/256 and 13/1152. Mixtures therefore attain zero. These examples need only two colours, so excluding the completely alternating triple alone does not cure the failure. The input is specified at the launch appointment and can be pulled back through A for a B launch.

## 2b · What the shared clocks establish

The same measured appointments are available on one five-holder path. The one-wait guarantee includes a real scheduled wait. Any bound on extra time must include that wait when using it. In the immediate protocol use the specified preparations or verify a nonzero contrast separately. A vanishing contrast can be cancellation. Neither the exchange timings nor a first statistical response calibrate travel within a visit, the duration of a proper tick or a radius. The [delay test](both_replies.md) needs its separate placement, propagation and sampling assumptions.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.live_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_live_echo"
~~~
