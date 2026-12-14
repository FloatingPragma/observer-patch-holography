# An exact entropy balance that fails a second preparation

**One analyser can be chosen to reproduce the three required entropy changes exactly.** Keep that analyser and move the correlation to the neighbouring contacts. The inferred area change at the smallest size vanishes. At the next size it reverses sign. The two sources have identical total score, mean pressure and mean integrated phase. This is a control for false agreement on the fixed-volume premise.

[Computation](area_analyser.py) · [Coefficients and settings](area_analyser.json) · [Direct replay](test_area_analyser.py) · [Initial test](central_entropy.md) · [Three regional responses](six_radii.md#three-regional-responses)

## 2a · Keep the reference and vary the source

Use the [six-holder releases](six_radii.md) with the same exterior, Level 4 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. At the uniform three-colour reference take the three derivatives toward outer, middle or inner less the derivative toward dephased. The [inner contrast](central_record.md) can be made from a single localized colour. The other two use the prepared mixtures. For all three one may use the same small positive or negative amplitude |t| ≤ 1/128. The perturbation of each marker row has absolute row sum 1/6 or less, so the resulting preparation is positive.

At diameter j=1,2,3 supply a phase θ on one selected ray at the right end, respectively 481, 483, 480. Ask for a ray at the opposite end 290, 291, 288 at first arrival after 1,3,5 continuing records from the first inward turn. Use independent copies. Both rays and the timing are supplied. Record both outcomes. At the reference the hit rate is 1/3 and the derivative of binary entropy E is ln 2 times the hit derivative.

### All aligned rays at each signed setting

Here the sender and receiver use the same ray. Let a,b,c be its squared overlaps with background, marker and unused colour, respectively. Common diagonal rotations leave the source differences and contact gates invariant, so only those three numbers enter. On the inner contrast the three entropy slopes in units ln(2)/768 are

    128(a+b−2ab) sin θ,
    −32a[2b(a−b)+c(a+2c)](1−cos θ),
    −16(a+b+ac) sin θ + [40ab(1−2a)−20a²c](1−cos θ).

To verify the identities, expand the pulse as I+(exp(iθ)−1)P. At zero angle the slope vanishes. Each other term has at most three factors of the ray projector including the receiver. Diagonal symmetry gives polynomials of degree at most three in a,b,c. Homogenize with a+b+c=1. The code verifies both phase quadratures on the ten normalized rays with nonnegative integer coordinates summing to three. Four distinct squared ratios on each edge determine its cubic. A difference vanishing on the edges is a multiple of abc and the interior point fixes it. All overlaps are dyadic before restoring the integer ray norms. At most thirteen contacts give denominator at most 2²⁶ in probabilities. The absolute sum before division is bounded by 12·9³ using the two column norms and the detector norm, well within exact binary64 range even after multiplication by 2²⁶.

There is also an obstruction at any common real angle. Let R₁,R₂,R₃ denote those three expressions. Then

    R₃−(5/8)R₂ = −16(a+b+ac) sin θ + 40ac(1−a)(1−cos θ).

A negative R₁ forces a strictly positive right side. Balancing the three local entropies with one positive gain would require R₃=(14/9)R₂ with R₂ negative, a contradiction. This also holds for a product distribution over ray and angle shared across sizes. Independence matters. For example take c=0 and the three aligned settings (a,θ)=(1,−π/2),(1/2,−π/2),(3/4,+π/2) with weights 611,14,960 out of 1585. The averaged triple is (−2304,−5760,−8960)/1585 in the same units. Coupling the angle to the ray can therefore imitate the desired ratios. The middle preparation still rules it out at the first visit.

For fixed a the last coefficient in brackets divided by a+b+ac is linear fractional in c. Except for the blind ray a=b=0 its absolute maximum occurs on c=0 or b=0. There it is bounded by 40/(6√3) or 20(3−2√2), respectively, by differentiation. Both bounds are below 16 tan(π/12). For every integer multiple of π/6 with sin θ nonzero the nearest and farthest slopes therefore have opposite signs. At the remaining angles the nearest response vanishes. Averaging aligned rays with positive weights at one common angle cannot balance the three positive local slopes.

### Change only the analysis ray

Fix the pulse ray (1,1,0)/√2 and θ=−π/6. On the first two colours write the analyser projector as (I+xX+yY+zZ)/2 with the usual Pauli matrices and x²+y²+z²=1. Its third row and column vanish. Put e=1−√3/2. The code evolves the six input columns in the full 729-word circuit. On the inner preparation it gives the three derivatives in the previous units

    −32x,   −16y−32ez,   8x−8ez.

These three linear forms are independent. **Any nonzero requested triple can be imitated up to a common positive factor.** Invert, then normalize. To imitate the negative of the local entropy slopes take (x,y,z)=(9e,−253e,149)/L with L the length of this vector before normalization. The following table retains that one analyser. Each entry gives the regional number H followed by the terminal number E. Convert H by ln(2)/(28800j) and E by e ln(2)/(768L).

| j | Outer H, E | Middle H, E | Inner H, E |
|---|---:|---:|---:|
| 1 | 9, 0 | 9, 0 | 18, −288 |
| 2 | 87, 1192 | 66, 1664 | 90, −720 |
| 3 | 333, 668 | 186, −1418 | 210, −1120 |

On inner, H′ + L E′/(600e) = 0 exactly at all three sizes after conversion. The analyser and gain were fitted to these slopes. On middle, the residual at j=1 is ln(2)/3200. At j=2 both derivatives have the same positive sign. Both preparations have [Q=3, mean pressure 1/6 and mean integrated phase π/2](phase_source.md) on their one-marker arms. Even independent positive gains at each size cannot restore balance. At j=1 and t=±1/128 the regional tangent predicts a difference of about 3.38×10⁻⁶ nats over the full interval. A finite entropy comparison must also control the Taylor remainder and statistical error.

## 2b · Why the smallest test fails for every analyser

On the middle and outer perturbations the reduction to 290 and 481 vanishes exactly. Every changed matrix entry joins two different marker positions, at least one outside this pair. During the first B contact the pair has no other exchange. Even an arbitrary joint instrument with independent memory confined to these two holders throughout this single contact therefore gives exactly the reference distribution. The measured regional entropy uses an additional neighbour in its idle-link comparison. This accounts for the discrepancy. [Allowing a second count](central_pair.md) changes what the central observers can distinguish.

This excludes a single-contact interpretation of that regional entropy as a compensating area recorded by the two holders alone. It leaves open a different region or a longer observer history. A physical fixed-volume argument still needs the common proper region, a separately justified conversion from its boundary readings to area and the identification of its stress.

## A stronger false positive with two counts

Even an exact match on all nine entries can be manufactured from the later reports. Use the [paired comparison](central_pair.md) with the same sign convention. Before reading the result choose one of four binary tests. Pool the results at each size. At the uniform reference every test has hit probability 1/3.

| Test | Change on the marker tangent | Tickets at sizes 1, 2, 3 |
|---|---:|---:|
| Plus pulse, equal signs | −o−i | 9, 66, 219 |
| Minus pulse, opposite signs | −o+i | 0, 21, 114 |
| Plus pulse, colour 2 at 290 | −m | 9, 66, 186 |
| No pulse, colour 2 at 290 | 0 | 155, 193, 0 |

Include two zero answers in both sign tests. The symbols o,m,i here are changes from the uniform reference due to the marker tangent. There are 173j tickets at size j. The terminal derivative is exactly −ln(2)Dⱼ/(173j). Thus adding 173/2400 times this terminal entropy derivative cancels the regional one at every size on the entire marker family. The weights were **chosen from the regional coefficients**. This test shows how a declaration can pass an entire family of comparisons.

The [stationary diagonal mixture](central_pair.md) gives every binary test its reference probability. Each product component gives uniform independent outcomes in the sign basis, and the pooled colour-2 frequency is 1/3. But each odd rate changes by −1/36. The three regional D changes are −3/4, −11/2, −52/3, so the proposed balance fails at every size. The [one-visit check](one_visit.md) sees the missing change directly. The geometry question requires independent evidence for which records measure the boundary of the same physical region.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.area_analyser"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_area_analyser"
~~~
