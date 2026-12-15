# Which triples keep the maximum entropy?

**Four of the ten divisions into halves can be balanced together. Only one cuts the guide into two contiguous halves.** A comparison of three mirror pairs explains why the alternating determinant launch cannot reach the [balanced reference](three_balance.md) by waiting, even if observers mix different release times. The balance selects a particular preparation within the steady family. The release rule preserves a whole family.

[Exact rates and certificates](mirror_sector.json) · [Calculation](mirror_sector.py) · [Independent marginal tests](test_mirror_sector.py)

## 2a · Terminal comparisons

Use the [six-holder chart](six_radii.md) with release `20261203-electric-seams-v1`, seed 2026120113, Level 4 manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Label 288, 291, 290, 481, 483, 480 by 0 through 5. Hold the exterior and parked lowers fixed. A serves 12,34 and B serves 01,23,45. Count continuing records including waits. These are simulated follow-ups on the five-dimensional six-colour singlet space. Use fresh copies at each stop with no earlier probe.

* On one common colour setting compare every pair of names. The odd probability of pair ij is pᵢⱼ=1−2 Pr(equal). This uses singlet symmetry. These rates test all ten divisions without coherent routing.
* On separate copies compare the exchange signs of **05, 14, 23**. Use supplied routing and [sign analysers](ordered_sign.md) on these disjoint pairs. Record all three bits, 1 for odd. Their parity tests reflection of the whole path. These nonlocal comparisons require bringing their records together.

Call a division flat if the reduced colour operator on **each** triple is uniform on its accessible 17 dimensions. A triple in this singlet has one alternating label and two octets. The symmetric ten-dimensional space has no conjugate on the other side. Flatness thus requires determinant probability 1/17 and each internal odd probability 9/17, since all nine pair-odd dimensions lie outside the symmetric ten. Equality of these rates is a necessary check. The positive cases below use independent partial traces on both sides, including coherences.

## 1 · The conserved mirror probability

Let Pᵢⱼ=(I−Sᵢⱼ)/2 for colour swap Sᵢⱼ, and let I act on the five singlets. The simultaneous sign projectors are products of three commuting factors Pᵢⱼ or I−Pᵢⱼ. Exactly 000, 011, 101, 110 and 111 have rank one each. Thus

    Z = (I−S₀₅S₁₄S₂₃)/2 = Π₁₁₁ = |z⟩⟨z|,
    z = (D₀₁₄−D₀₂₃)/√48,

where D denotes the raw product of determinants in increasing site order. Its norm is 6. Both complete matchings commute with reflection. The probability α of odd parity is conserved under every sequence of these matchings, common colour rotations, and classical mixtures of such histories. Mixing independently chosen stopping times also preserves it.

The [alternating launch](ordered_sign.md) D₀₂₄/6 has **α=0**. Even if a preparer reorders the six sites arbitrarily before release, the ten possible determinant products have α equal to 0 or 1/3. They cannot reach α=13/17. This argument allows no outcome-based selection, isolated contacts breaking reflection, or extra preparation operations between visits.

### What steadiness selects

The native turns are exp(−iπPᵢⱼ/2) up to the common electric phase. The sums of active odd projectors have distinct turn phases for integer eigenvalues 0 through 3. Commuting with each sum is equivalent to commuting with each complete matching. The stacked commutator equations have rank 23 on 25 entries, leaving precisely I and Z. Hence all preparations steady through A and B separately are

    ρ = αZ + (1−α)(I−Z)/4,       0 ≤ α ≤ 1.

The probability of the determinant on a triple c equals the expectation of the product projector |D꜀⟩⟨D꜀|/36, since its partner must then also be alternating. Write the side containing 0 to specify each division.

| Triple and complement | α for its own determinant product | Determinant rate in ρ |
|---|---:|---:|
| 012, 013, 024, 034 | 0 | (1−α)/4 |
| 014, 015, 023, 025, 035, 045 | 1/3 | (1+α)/6 |

The first four choose exactly one holder from each mirror pair. Only they can have rate 1/17, and only at **α=13/17**. Direct contraction gives the entire marginal (I₂₇−Π_symmetric)/17 on all eight of these triples at ρ★=(I+12Z)/17. The other divisions give 5/17. In particular the shifted 123 and 234 each fail. Every mirror pair has odd probability 15/17, every other pair 9/17.

Uniform mixing over the ten products gives I/5 and determinant rate 1/5. Even a random averaging protocol that mixes both whole matchings with a positive chance to wait leaves the alternating launch in the even sector. For independent identical choices with all three probabilities positive, the limiting ensemble is (I−Z)/4. Indeed a convex average of these unitary conjugations contracts the Hilbert–Schmidt norm, with equality only on their common fixed space because the identity is included. The orthogonal complement is invariant and strictly contracted. This supplied random protocol gives 1/4 on 012.

**A supplied preparation that succeeds.** With probability 5/17 prepare the uniform product mixture. Otherwise use a mirror-odd projection on D₀₁₄/6. Success has probability 1/3 and produces z up to phase. With fresh retries this branch requires three attempts on average. Keep the failures and the number of attempts in the preparation log. The delivered ensemble with the branch label withheld is ρ★. This uses a supplied choice of weights, a coherent comparison and feedback. The success rate of the herald alone cannot justify these weights.

## 2a · Sharp test at a single stop

Any three of the four divisions choosing one holder per mirror pair cover all twelve nonmirror pairs. On every singlet the odd sum over all pairs is 9. The three mirror pairs alone have operator sum 2I+Z−2Π₀₀₀ by their five possible signs. Thus if all twelve nonmirror rates agree with 9/17 within ε,

    2 + α ≥ 9 − 12(9/17+ε),       α ≥ 11/17 − 12ε.

Even arbitrary initial reorderings fail for ε < 4/153, or an equal-name error below 2/153 per pair. No assumption of steadiness enters. The bound at ε=0 is attained by weight 11/17 on 111 and 2/17 on each double-odd sector.

Two divisions do not suffice in general for this instantaneous mirror test. Put V=Π₀₁₁+Π₁₀₁. The compression of P₀₁ to V has eigenvalues 1/2 and 1. Its lower projector is L=2(V−VP₀₁V). The mirror-even mixture (2Π₀₀₀+15L)/17 is flat on 012 and 013 with their complements. The tests check both controls on all twenty three-holder marginals. Neither control is claimed as a free release from D₀₂₄.

## 1 · A finite check without assuming layer steadiness

Repeat A then B. Before each A compare the same six internal pair rates for a proposed division, on copies released from one common launch. Let F=BA. If the rates were flat throughout, their sweep averages would be flat too. The average X of the launched preparation over powers of F is positive and commutes with F. It keeps α. The exact characteristic polynomial is

    (x−i)(4x⁴−x³−x+4)/4.

The five distinct phases make I, Re F, Im F, Re F², Im F² a Hermitian basis of the commutant, with real and imaginary parts taken using the adjoint. Multiplying a linear dependence by F² would give a polynomial of degree at most four vanishing at five points. For each division impose tr X=1 and tr XPᵢⱼ=9/17 on its six internal pairs. The [rank checks](mirror_sector.json) give three conclusions.

* For each of the six divisions containing an internal mirror pair, the coefficient and augmented ranks are 5 and 6. All-time flatness on both sides is impossible.
* Any two distinct divisions among the other four force X=ρ★. This fixes the sweep average, without requiring the initial preparation to equal its average.
* Even **one** of those four divisions is impossible from any mirror-even launch. Adding tr XZ=0 gives a unique candidate in each case. All four have det(X+Z)<0, impossible for positive X. For 012 this determinant is −135349091656/88267171278243.

A finite window suffices for these exact exclusions. Each rate minus its target is a sum of powers of phase ratios. The quartic gives two conjugate pairs on the unit circle, yielding at most nine ratios including 1. The isolated phase i contributes at most eight more. Thus 17 consecutive zero deviations force every coefficient to vanish by Vandermonde inversion. On the even subspace the isolated phase is absent and nine pre-A stops suffice. These counts are sufficient and carry no finite-noise guarantee. The single-stop bound above has an explicit error allowance.

## 2b · Scope

The divisions are sets of measured colours. Only 012 versus 345 cuts the open path into two contiguous triples. Assigning shared spatial balls, fixed proper volume or an area response to the other selections needs independent geometry. The release protects a measurable parity. An independent reason for selecting its balanced population remains open.

Run from the RER root.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.mirror_sector"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mirror_sector"
~~~
