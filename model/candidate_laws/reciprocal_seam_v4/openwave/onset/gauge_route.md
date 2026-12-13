# Does the delivery test force coherent motion?

**Yes on a single beside a vacancy, if the original phase settings and the stay result are retained.** The first two visits in the [five-level comparison](../../CELL.md) determine the free contact on this preparation, even among stationary quantum channels that can leave an unread record. The result then predicts every later stop. The twelve booked directions alone leave room for a rival which slowly loses spatial coherence.

[Source and controls](gauge_route.py) · [Predictions](gauge_route.json) · [Independent checks](test_gauge_route.py) · [Colour-background test](choice.md) · [Gauge comparison](../../GAUGE.md)

## What was already specified

The [original one-cell experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/d7f16fcd357d67efc83cceb28fb52314f76964d0/model/candidate_laws/reciprocal_seam_v4/cell.py#L62-L103) checks first and second arrivals, the branch which stayed, and the reference phases. Its [delivery test](https://github.com/FloatingPragma/observer-patch-holography/blob/d7f16fcd357d67efc83cceb28fb52314f76964d0/model/candidate_laws/reciprocal_seam_v4/GAUGE.md) takes the second arrival to the original port. These tests precede the [single-signal persistence analysis](https://github.com/FloatingPragma/observer-patch-holography/blob/3bc84f750/model/candidate_laws/reciprocal_seam_v4/research/registered_persistence/PLAN.md). The rate was already chosen. The inference below asks which competing processes can reproduce that instrument. In particular **freeze the correcting phases across models**. Applying each model's own preferred corrections would change the test.

Use A = 0, B = 16 on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The deposited chart supplies the wiring. A holds one single i, B a vacancy. Hold the other four labels in ascending order along 0 → 3 → 1 → 18 → 28. This embedding of the registered cell preparation is new. Its reference charges and prices coincide with the original. The code checks the outward sums on all 80 holders in both locations of every input. The 0–16 reading is zero at A and −qᵢ on transfer to B, in thirds. The two words Aᵢ and Bᵢ include that link. A single can return from B with the corresponding reverse write.

Supply fresh launches, a coherent reference, aligned continuing records and a phase calibration. Only 0–16 acts during release. Stop each copy once after one or two visits. On sharp copies record the probability that each holder has the stock. On coherent copies use the equal sum of all five inputs, each correlated with its orthogonal held reference. On the selected terminal branch correct the five phases and project onto the corresponding equal sum with its reference. Include every launch. Here are the calculated joint probabilities before any conclusive filter.

| Terminal branch | Colour | Upper | Lower | Branch and reference pass | Same pass on noisy control |
|---|---:|---:|---:|---:|---:|
| A after one | .500003728 | .500000000 | .500301924 | .500062615 | .499870849 |
| B after one | .499996272 | .500000000 | .499698076 | .499937371 | .499937371 |
| B after two | .999965254 | 1 | .997188556 | .999416553 | .999416553 |

The first three columns are branch probabilities conditional on a sharp input. The last two use all five labels together. The numerical differences concern fresh comparisons on the measured wiring. The sealed archive contains no release flight.

## The inference without assuming a reversible contact

Assume a single stationary channel on the two addresses, five singles and their correct link readings. Each use has a fresh environment. The held records are untouched apart from their specified phases. The initial input can be entangled with them. The comparison excludes extra accessible stock types, loss to an untested output and a controller carrying memory between uses. It allows an arbitrary isometry W into the same ten words and any unread environment per visit. Include the known holding phase per label in the visit. Equivalently remove the known exterior phase in every calibration. The two descriptions agree for a channel preserving the labels. If allowing arbitrary intermediate relabelling, apply the argument after removing the known holding phases on the reference itself.

Denote the registered two-by-two matrix of label i, in order A,B, by

    Uᵢ = [[aᵢ,cᵢ],[bᵢ,dᵢ]],          hᵢ = bᵢ(aᵢ+dᵢ).

Its entries follow by exponentiating the [isolated contact](../../SPEC.md#the-local-comparison). In particular aᵢ,bᵢ,hᵢ are nonzero, |aᵢ| = |dᵢ|, and for the neutral upper u, dᵤ = aᵤ and |aᵤ|² = |bᵤ|² = 1/2. This last equality makes |hᵤ| = 1. The three phase settings remove the arguments of aᵢ,bᵢ,hᵢ respectively.

1. **Separate the three reference tests.** For one branch let pᵢ be its sharp probability and vᵢ the corrected environment vector left on the correct output label. Its norm is at most √pᵢ. The pass probability is ‖Σvᵢ‖²/25, at most (Σ√pᵢ)²/25. Equality requires no incorrect label and one common unit vector times √pᵢ on every arm. Each registered pass saturates its own bound. This is an exact equality of predicted probabilities, proved by the registered amplitude formula. Thus

       W Aᵢ = aᵢ Aᵢ α + bᵢ Bᵢ β,        Π_B W₂ Aᵢ = hᵢ Bᵢ γ,

   with α,β single-visit unit vectors, γ a two-visit unit vector, and W₂ two successive uses. The old environment is never reused.
2. **The upper rules out a location mark.** The A component at the second visit vanishes on u. Its two terms are aᵤ² Aᵤ α ⊗ α and bᵤ (Π_A W Bᵤ) ⊗ β, with the oldest environment last. Since aᵤ is nonzero, β = ωα for some unit phase ω. The A component of W Bᵤ is now −aᵤ²/(ω bᵤ) times Aᵤ α. Orthogonality to W Aᵤ forces the component along Bᵤ α to be aᵤ. These two terms already exhaust norm one. Hence γ = ω α ⊗ α.
3. **The reference transfers this conclusion to every charge.** The second B reading gives Π_B W Bᵢ = (hᵢ/bᵢ−aᵢ) Bᵢ α = dᵢ Bᵢ α. Orthogonality to W Aᵢ gives the component along Aᵢ α as −conj(ω bᵢ/aᵢ)dᵢ = conj(ω)cᵢ. The norm is again exhausted. There is no channel left to copy a colour or a route. The recovered contact on each label is

       D Uᵢ D†,           D = diag(1,ω),

   with the **same** D on all five labels and the environment always α. A change of phase convention at B is invisible to the three tests. Its phase cancels between consecutive visits.

This uses no price ordering for a switch. The phase conditions apply to the original successful and unsuccessful arms. A maximum computed after independently retuning the phases would only show that an alignment exists.

### A reciprocal check if the phases are unknown

For a label-preserving channel suppose the three conditional branch alignments are exact but only known up to individual label phases. Keep the calibrated upper, including equal first probabilities and certain second arrival. The upper still forces the single common environment α on both first outcomes and a common environment α ⊗ α on second arrivals, up to phases. On a colour or a lower let p be the first arrival probability strictly between zero and one. The B component of W Bᵢ must now lie along Bᵢ α, with unknown coefficient d. The squared norm consumed by this and its required orthogonal A component is |d|²/(1−p). Put r = 1−|d|², the probability of a reverse transfer on that same balanced pair starting at B, including the −qᵢ link.

    probability left for an extra pointer on return = (r−p)/(1−p).

Thus measuring r = p forces the channel to be reversible on that label even without knowing the precise correcting phases. This test requires the complementary preparation. It leaves label phases unresolved. A common colour symmetry or a separate reference comparison is needed for a private phase answer. The identity follows from isometry, without requiring the reverse by a postulated energy balance.

## What a receiver can now predict at every age

Use a single colour 2 or 3, or their sum or difference, with **one fixed exterior for all four trials**. For instance keep the tail for 2. Only the colour name changes. All electric readings and the held price are the same. The registered operation uses no spectator labels beyond that price. This independence is essential when transferring the held-reference test to a private local answer. The receiver gets no copy of the input from the held system.

The recovered matrix is identical for colours 2 and 3. Thus for every stop the private answer factors from location. A holder who finds the single can answer in either announced basis with probability one. The absent launch gives no stock. On separately prepared copies at matched count n, reconstruct the two-address density Rₙ from location and two quadratures of the full exchange, including its link. The quadratures use the odd sign and a terminal quarter phase at one holder. The contact angle need not be inferred from a stability score.

* The equal-age comparison (1−tr Rₙ²)/2 is zero. The same comparison one count apart, (1−tr RₙRₙ₊₁)/2, is **.249998136** for every n. Both follow from preserving the overlap of the launch and its one-step image. Parking gives zero on both.
* At one or both of any **two successive counts** |(Rₙ)₁₂| is at least √min(p,1−p)/2, here **.353552** rounded down. Apply the [two-axis inequality](../consensus/Window.lean) with total pair weight one. An unread location copy immediately before analysis erases the contrast. The absolute phase ω rotates its quadratures but leaves the magnitude fixed.

There is no chosen detector window in these implications. The [calculation](gauge_route.json) checks every consecutive pair through 4,096, plus selected individual stops. This is one released mobile signal. It tests neither binding nor a three-colour background.

## A control preserving every booked response

For each label write s = a+d and choose v = |a|s/|s|. Take

    K₀ = [[v,−conj(b/v)(s−v)],[b,s−v]],
    K₁ = √(1−|s−v|²/|v|²) |A⟩⟨B|.

Use the direct sum of each K across the labels and discard the shared pointer. The coefficient is real since 0 < |s| ≤ 2|a|. The two columns of K₀ are orthogonal. K₁ restores the missing squared norm. Neither operation changes the label. The first B amplitude is b and the second is b(v+s−v) = h. Every history with a nonzero pointer has zero B amplitude through that second visit. Consequently **all 904,320 booked probabilities** after two-count delivery match, as do the joint ranks 9,10,12 and the arrival, refusal and absence probabilities. The [independent replay](test_gauge_route.py) compares the entire filtered panel against the earlier calibration. The private colour answer still succeeds.

The control moves the first A reference pass by .000191766. Error below .000095 on each prediction separates them. It also changes r−p by .000034746 on a colour and .002810798 on the lower. At count 4,096 the equal-age comparison rises to .06193 on a colour. Recoding the first stay phase after seeing the competitor would hide the early difference. A persistent controller could instead take the first two registered visits and then park forever. The third arrival differs by more than .48 on that control. These examples delimit the observation and stationarity hypotheses. Finite errors on the first two comparisons do not certify exact purity through unbounded waits.

## What remains independent

The [finite gauge theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L184) concerns the complete booked current. It does not require the three free-delivery readings. Within closed stationary two-address gates, even a **nonzero** probability of delivering each colour at visit two forces 0 < p < 1, since both a hold and a whole transfer give zero on that visit. The stronger three-arm result also handles unread records. Its inputs are predictions of a designed service with calibrated settings. Independent evidence for requiring those comparisons still matters to a full-credit forecast. Neither this exact inference nor the noisy control fixes the launch trigger. Both leave the [whole swap between two occupied colours](choice.md#a-rival-on-the-same-alphabet) available. No grade or rule changes here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$m.gauge_route" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_gauge_route"
~~~

Omit `--mounted` to use the deposited chart.
