# Three independent motions at one junction

**Observer 726 releases one colour. On separate trials 1049, 727 and 732 each detect it after three local writes. Their displacements from 726 span three directions.** In a second experiment the observers keep the initial location frequencies exactly fixed. Three independent preparation changes then vary the mean velocity in three independent directions, including a neighbourhood of rest. The small third response depends on the electric phase for these preparations.

[Measured probabilities and reconstruction](junction.json) · [Experiment](junction.py) · [Independent calculation](test_junction.py) · [Scalar identities](CarrierMotion.lean) · [How the observers measure a displacement](README.md)

## 2a · One release, three possible departures

Use Level 3, seed 2026120113, of `20261203-electric-seams-v1`. The mounted manifest SHA-256 is `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The archive SHA-256 is `61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130`. The [inventory](registration.json) checks the contacts in observer 0's component. The releases below are simulated follow-ups on the [v4 law](../../SPEC.md).

There is a vacancy at every station of the junction except for one colour. Outside the junction two colours at 1048 and 1051 and a lower at 1054 balance it. In thirds, keep 1048 → 1051 at 1, 1051 → 1049 at 2 and 1049 → 1054 at 3. All other exterior fluxes vanish. Hold spectators fixed. The [test](test_junction.py) verifies the divergence at every holder for every placement.

Identify a release and three subsequent records at each holder. Each endpoint witnesses its own service. A wait is also a write. The supplied correspondence of records and the registered priority give the following visit order. The clock unit throughout is one local write.

| Destination from 726 | Port pair | Priority | First possible write | Detection at write 3 from a sharp start at 726 |
| --- | --- | ---: | ---: | ---: |
| 1049 | 0, 8 | 9 | 1 | .499996272 |
| 727 | 3, 0 | 12 | 2 | .250000000 |
| 732 | 1, 2 | 13 | 3 | .125000932 |

The remaining probability .125002796 is a detection at 726. For the single-contact probability p and q = 1−p, the four probabilities are p, pq, pq² and q³. Each leaf is visited only once, so the final reading identifies the sole departure if one occurred. For this sharp release the four possible displacements over three writes are the three rows of D below and zero. A single particle has four possible outcomes here.

## 2b · A third direction requires both reports

726 sends the settings (0,1,4) and 1049 sends (5,8,9). Each team reconstructs the three displacement rows D from the differences of the two signed terminal responses, divided by two. The [slow-band identity](../../../../../Lean/Screen/PortGramRepairBand.lean) gives the common upper bound of three. The outgoing ports 0, 3 and 1 at 726 alone have rank two. Including the matching receiver's port 8 supplies the missing comparison.

Write c = 1/√5, a = (1+c)/2. In the order of the table the two teams obtain

    D Dᵀ = [[ a, −a,  0],
            [−a,  1, −c],
            [ 0, −c,  1]].
    det(D Dᵀ) = (1−c)/10 > 0.

The [Lean calculation](CarrierMotion.lean) checks this determinant. The altitude of the first displacement above the plane of the other two is √((1−c)/8), exactly the magnitude of the independent perpendicular response on the Level 2 guide. The two levels have separate observers. This identity compares their predictions without identifying their origins or clocks.

The exchange of pilot colours determines the orthogonal transformation R before comparing displacements. Fix the origin at the common release site. The two reconstructions give D₂ = D₁ R. Presence at leaf j is equivalent to the outward electric reading at 726 dropping by one from its value with the colour at 726. Those three reference readings are (1,0,0). Consequently a team using the changes Δf of leaf frequencies obtains Δf D₁/3 while a team reading only changes ΔE of mean electric records obtains −ΔE D₂/3. These velocities agree under R. The largest discrepancy in the ten mixtures below, including the prediction from isolated trials, is below 10⁻¹² in the calculation.

## Changing the velocity at the same initial position

The previous departure experiment leaves open how many components of motion can be varied **without changing any initial location frequency**. For each leaf j prepare two repeatable trials.

1. For the positive trial start at 726, isolate its contact with j for one v4 comparison and then release on the full junction. For the negative trial start at j and use the same contact. All possible placements have the same exterior. Do not read which end holds the colour during preparation.
2. Measure p on separate copies. Use the preceding procedure with weight λ = 1/(2q). In the remaining fraction start sharply at the opposite end with no preparation comparison. Each trial now starts the full release with half the detections at each end. The isolated comparison widens no exterior and needs no adjustable relative phase. The weights, isolation and aligned release are supplied.
3. Read presence and electric frequencies on separate copies at release and three writes later. Use all attempts. For each j take half the difference of the positive and negative final leaf frequency rows. The measured matrix M is

       [ .499961526  −.249978899  −.124990381 ]
       [ 0            .254895682  −.127446891 ]
       [ 0            0            .007575779 ]

Choose each pair with probability 1/8. Within pair j choose the positive trial with probability (1+tⱼ)/2 for −1 ≤ tⱼ ≤ 1. With the remaining weights 1/16 at 726 and 3/16 at each leaf use sharp starts. The resulting location frequencies are exactly 1/4 at all four stations for every t. At t = 0 the balanced trials average to the two sharp starts with equal weights. A unitary transition preserves the uniform mixture. The mean velocity at t = 0 is therefore zero. By addition of the measured frequencies,

    v(t) = t M D / 24.

Both factors have full rank. The image contains a ball about rest. Its radius is at least the smallest singular value of MD/24, numerically .0000588294 in contrast units per write. A conservative analytic lower bound of .00002 follows below. The deposited trials include all eight corners and rest.

The starting mean position can also vary independently. Add small signed weights u summing to zero to the four positive sharp weights. The initial mean moves by u_leaves D. If T is the transition matrix measured on the four sharp launches, the velocity gains [u(T−I)]_leaves D/3. The position map in the three independent leaf weights and the velocity map in t are both invertible. Hence all sufficiently small changes of mean position and mean velocity around the uniform centre at rest are jointly possible. The tenth mixture checks both changes together. This open set concerns ideal preparation probabilities and ensemble means. Finite records estimate them to finite precision. Individual locations still take four values.

## Why the small third comparison survives

Here is an independent derivation using the registered electric prices. Set e = 1/216, g = π/4, w = √(g²+e²), p = (g sin(w)/w)², q = 1−p and φ = arctan(e tan(w)/w). Since sin(w)/w decreases between g and w, p < 1/2, so the balancing weights are probabilities.

The internal prices of the four placements in site order are (2e,0,4e,4e). For visit j remove the common active phase exp(−i[g+(price₀+priceⱼ)/2]). The two stays have amplitudes √q exp(±i sⱼφ), with the plus sign at 726 and s = (−1,1,1). Transfer has amplitude i√p. A waiting placement instead keeps its full electric phase. The isolated preparation uses the same pair after dropping any common spectator price.

The half-difference at the first visit to leaf j is hⱼ. To get the interference term multiply the two stays from preparation and detection at 726 by the relative phase of all earlier hub stays against waiting at j. The factor 2λq is one. Explicitly,

    θⱼ = 2sⱼφ + Σₖ<ⱼ [sₖφ − g − (price₀+priceₖ)/2 + priceⱼ]
    θ = (−2φ, φ−g+3e, 2φ−2g+4e)
    hⱼ = p q^((j−1)/2) cos θⱼ.

The earlier leaves have identical readings in the two trials. The hub loses exactly the excess hⱼ, and each later visit transfers a fraction p of the remaining difference. Thus

    M = diag(h) [[1, −p, −pq], [0, 1, −p], [0, 0, 1]].

The [inverse](CarrierMotion.lean) recovers each preparation imbalance from the three excesses. For an explicit bound, .785 < w < .786, .49 < p < .5 and .005 < φ < .007. These inequalities follow by bounding tan(w) between 1 and 1.01 and sin(w) between sin(g) and sin(.786). In particular cos θ₃ = sin(2φ+4e) > .028. Every hⱼ exceeds .006. The inverse triangular factor has diagonal one and all three strict upper entries p, so its spectral norm is at most 1+2p < 2. The smallest singular value of M exceeds .003. For D the product of its largest two singular values is at most (2+a)/2 by the trace. The determinant then gives a smallest singular value above .17. Their product divided by 24 exceeds .00002.

**Two discriminating controls.** Marking the initial location and discarding the result eliminates every signed change. In a changed-law calculation with electric phases removed in both preparation and flight, e and φ vanish and θ₃ = −π/2. The same instrument then gives rank two. This loss concerns the three preparations above. Other preparations remain possible. Neither control alters the carrier rank.

**Precision.** Both three-by-three tables of raw signed displacements before frame inversion have least singular value above .126. Each pilot arrival used is above .124. With 10⁻⁶ absolute error per raw arrival or joint probability the signed error is at most 3 × 10⁻⁶/(.124−10⁻⁶), hence the matrix error is below .000073. With the same accuracy per balanced terminal frequency the error of M is at most .000003 in operator norm. Each rank survives. These bounds assume the stated preparation weights and matching. An uncontrolled difference at release would need to be measured and propagated separately.

## What can observers predict with two numbers?

Give both teams the same eight mixtures with tⱼ = ±1. The target is the vector of three final leaf frequencies. Fit a constant and three coefficients per leaf on the four settings with t₁t₂t₃ = 1. The [forecast test](test_junction.py) recovers the other four frequency vectors within 10⁻¹². These are predictions within the same simulation using the affine mixing law.

Suppose instead that a receiver uses two real numbers per preparation, a fixed offset and a fixed linear conversion into the three frequencies, with no other message about the preparation. Even an arbitrary encoder then puts all predictions in a single affine plane. Project onto its unit normal b. Across all eight settings the mean squared error along b is at least ‖Mb‖²/64. Indeed the true frequency row is (1/4,1/4,1/4) + tM/8. The mean of t is zero and its second moment is the identity, so the best offset removes only the constant. The minimum root mean squared Euclidean error over planes is σ_min(M)/8, attained by orthogonal projection onto the best plane. It is .00077311 in the saved records, even allowing the fit to see all eight answers. At least one probability must miss by more than .00043. The analytic bound above already guarantees a miss above .00021.

This test singles out three independent linear predictions. Three electric changes carry the same information as three velocity components because D is invertible. A nonlinear code with an agreed lookup table can also distinguish the eight cases. The test measures neither the cost of that table nor whether successful observers or their rules persist. See the [selection hypothesis](../paired_space/SELECTION.md).

## Domain and reproduction

The result uses the calibrated signed port ruler and aligned local writes of the [five-site experiment](README.md). It establishes branching motion and an open range of **mean** velocities under repeatable preparations. It leaves open a shared proper length, an extended region of individually accessible positions and the correspondence with a signal ruler or gravitational area. The Level 4 gravity junction does not share this rank.

From the research repository, run

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
python -B -m "$m.junction"
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_junction.py
```

