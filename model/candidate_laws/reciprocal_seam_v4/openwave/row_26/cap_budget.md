# When does a finite sky budget make entropy stationary?

**At C, observers can group their seven answers into 28 equally likely labels. This makes one proposed entropy balance exact to first order. At either neighbouring centre the same seven answers cannot do this, even with a different grouping.** A finite alphabet gives an upper bound. Reaching it at the reference and independently identifying the boundary term with area at fixed volume are separate tests.

[Frequency and grouping table](cap_budget.json) · [Construction](cap_budget.py) · [Checks](test_cap_budget.py) · [Gravity premises](../GRAVITY.md)

## 2a · What the seven observers compare

Use [the same A…G preparation](guide_entropy.md) on the [registered guide](seven_flow.md), release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups with equal charges, one colour 2 among six colours 1, supplied exterior at G and matched continuing writes including waits. On fresh copies at write five or six, each holder reports ± from the aligned basis (|1⟩±|2⟩)/√2. Pool seven answers by trial identity. Keep every trial. Use natural logs.

Supply the half-quiet reference, equally mixing a uniform definite mark and the coherent uniform mark. By the sign amplitude calculation in [the regional comparison](guide_entropy.md), a specified word of m signs with sum s has probability

    (14−m+s²)/(14·2ᵐ).

For BCD, the two unanimous words each have probability 5/28 and the six split words each have 3/28. Let p denote the eight-word histogram and u the fraction unanimous. The proposed number d of outside labels for each word is five or three respectively. Its mean log dimension is

    Z = Σ pᵢ ln dᵢ = ln 3 + u ln(5/3).

A test of this interpretation must check whether the outside records actually support those labels. In units of 1/224, full seven-word weights are 1, 2, 4 or 7. Within each BCD word, order the 16 continuations by decreasing reference weight, breaking ties by the seven signs A…G with minus first. Assign each to the first bin where it fits, capacity eight. The [table](cap_budget.json) gives the resulting bin of every word. All 28 bins fill exactly. With only three of the four outside signs even the all-plus transcript has weight 11/224, too large for one uniform label. This remains true for an adaptive choice of those signs. Any uniform refinement preserving BCD needs a multiple of 28 labels since 3/28 is in lowest terms.

### What saturation proves

In the [finite central-sector convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) take these classical words as the sectors with no residual bulk block entropy. For D=Σdᵢ and the refined answer R, the exact relations are

    H(p)+Z = ln D − KL(p ∥ d/D),
    H(R)   = H(p)+Z − Σ pᵢ KL(R|i ∥ uniform on dᵢ).

Thus the dimension bound is attained exactly for p=d/D. For the actual refined entropy one also needs uniform conditional labels. Both tests pass at the reference. Both derivatives vanish along any differentiable two-sided variation there, with the grouping fixed. At finite displacement, actual conditional entropy can be lower than Z. A stationary derivative in just a few directions would by itself prove neither equality.

### Held response and controls

Use [the steady changes](guide_balance.md) X/7 and Y/7. For direction X/7 the two endpoint preparations replace the definite branch by (I±X/16)/7, keeping its probability 1/2. Repeat with Y. They are the points t=±1/32 along the respective direction. Subtract the two measured histograms and multiply by 16. This gives the exact probability slopes because the mixtures are affine. Evaluate entropy derivatives using the reference histogram. For the BCD record, δH=−ln(5/3) δu.

| Write | Direction | δu | δH | δZ |
|---|---|---:|---:|---:|
| 5 | X/7 | −1/7 | ln(5/3)/7 | −ln(5/3)/7 |
| 5 | Y/7 | 0 | 0 | 0 |
| 6 | X/7 | −1/7 | ln(5/3)/7 | −ln(5/3)/7 |
| 6 | Y/7 | −1/7 | ln(5/3)/7 | −ln(5/3)/7 |

One nonzero slope is about 0.07297509 nats per unit t. Absolute uncertainty ε in each endpoint u gives slope error at most 32 ln(5/3) ε at exact calibration. For these four tests the exact frequency tables give

    0 ≤ ln 28 − H(p) − Z ≤ (12/35) t²,
    0 ≤ ln 28 − H(R)     ≤ (3/4) t².

Use KL(p₀+tδp ∥ p₀) ≤ t²Σ(δp)²/p₀, and likewise for R. At five Y changes refined frequencies even though the whole BCD histogram stays fixed.

* Keeping the raw seven signs gives entropy slopes 0.42487128 and 0.21243564 at both writes. Giving every BCD word all 16 outside labels keeps Z constant and misses the nonzero BCD slope.
* Reuse d at one-quarter quiet weight with the same tangent X/7. The unanimous and split probabilities become 17/112 and 13/112 per word. Then δ(H+Z)=ln(51/65)/7. The code uses the reference calibration.

### Can the six-owner instrument supply the same sky?

The [six-owner preparation](code_stationarity.md) has **132 equiprobable refinements** conditional on its two strict births. It saturates its own bound on twelve openings. Keep every accepted refinement, use only that record once and allow any deterministic grouping. For the 28 uniform labels above the closest grouping assigns five refinements to each of 20 labels and four to each of eight. Moving one count from a bin above five to one below five, or from above four to below four, cannot increase the sum of absolute errors. The sharp minimum total variation is therefore

    [20 |5/132 − 1/28| + 8 |4/132 − 1/28|]/2 = 10/231.

Even for the eight BCD words alone, independently rounding 132 times their target frequencies gives 24 twice and 14 six times. These nearest counts already sum to 132, so the sharp minimum total variation is 1/154. No fixed finite number of independent 132-way records gives exact equality, since their denominators lack a factor seven. The margins above apply to one record. This excludes just that transfer. Rejection, extra randomness and different records require their own calibration. The [independent survey at the original guards](guard_pilot.md) still has to relate the completion slope to physical area at fixed proper volume.

## Overlap test at B and D

ABCF and CDEG each have reference probabilities (5,7,13)/112 per balanced, three-to-one and unanimous word respectively. A uniform refinement must have at least 112 labels, at least 13 under each unanimous word. Only eight continuations are available. A supplied independent four-valued uniform answer suffices to pack each region separately by the same rule. At least four values are necessary even with unequal weights, since a word of probability 7/224 must be split into pieces of mass at most 1/112.

**Even the first derivative fails for every available dimension.** Allow any integer dᵢ from 1 through 8 per four-sign word. If the expected log dimension cancels the bulk slope, then

    Σᵢ nᵢ ln(dᵢ / wᵢ) = 0,       wᵢ = 112 p₀ᵢ,      nᵢ = 896 δpᵢ.

The nᵢ are integers by the exact sign counts. At either centre and either stop, the two unanimous nᵢ sum to −32 on X/7 and −64 on Y/7. Exponentiate. The factor 13 from wᵢ on those two words cannot cancel because all other wᵢ and every dᵢ are smaller. This rules out exact cancellation even if dimensions vary by centre and stop.

For a quantitative check fix the dimensions across stops. Average the Y/7 slopes equally over five and six. Both unanimous probabilities fall by 1/28 each. Two balanced words rise by 1/28 each, `-+-+` and `+-+-` at B or `--++` and `++--` at D, with no other changes. Cancellation would require the product of the two unanimous dimensions divided by the product for those two balanced words to equal 169/25. Checking all four integers gives the sharp minimum absolute slope ln(507/500)/28 ≈ 0.00049653, attained at ratio 20/3. At least one of the two individual stops must miss by that much. This tests expected log dimensions of deterministic continuations on these seven answers. Whether the transfers preserve independently measured proper volume remains open.

### Can a supplied common code pass every region?

A single uniform label from which all seven regional words can be recovered must recover the full word because the regions cover A…G. A weight of 1/224 forces at least 224 labels. At this minimum a word with weight n/224 needs n equiprobable subdivisions. A shared independent auxiliary answer with ten values suffices. Give it probabilities equal to the interval widths cut out of [0,1] by all fourths and sevenths. This partitions into 1, 2, 4 or 7 equal bins as needed.

Ten is minimal for that independent auxiliary at 224 labels. Its outcomes must simultaneously admit a partition into four and one into seven equal masses. Connect the two corresponding bins for each outcome. Each connected component must have equal mass counted on either side. Coprimality forces all 11 bins into one component, requiring at least ten edges. This control shows why adding external randomness can manufacture saturation.

## 2b · What remains for G4

The [fixed-volume theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) applies if the ceiling depends only on proper volume on the admitted path and the proposed boundary term agrees with independently calibrated η times area, up to a fixed-volume constant. For BCD the predicted **area change** would then obey ηδA=ln(5/3) δu. The same slope identification alone suffices to transfer first-order cancellation. Choosing area from u would build in the answer.

This is a finite test of the entropy premise on one record. It supplies the preparation, sign detector and grouping. A geometric inference still needs the physical overlap regions, a proper-volume comparison, a common area calibration and evidence that the tested record is the required bulk entropy. No other guide's geometry is transferred here. The [common-stress test](guide_entropy.md) remains independent.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.cap_budget"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cap_budget"
~~~
