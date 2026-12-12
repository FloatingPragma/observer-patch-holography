# What an exact price fixes on the complete Level 1 chart

[Comparison](README.md) · [Calculation](spectrum.py) · [Integer certificate](spectrum.json) · [Independent check](check.py) · [Scalar implications](Exchange.lean)

Use [balanced electric readings](../../../SPEC.md#electric-seams), integer outward sums q in thirds, c2 areas, the c4 bracket and action unit and [quantized c5 work](../work_record/energy_reference/README.md) above one vacuum. Fix the constant magnetic component. Exact conservation is an extra hypothesis on competing operations. The discrete phase per clock record is a different quantity.

For incidence D and grounded graph inverse G the unique steady current at fixed divergence is DᵀGq. Its face circulation vanishes. Every difference at fixed divergence is a circulation, since there are 105 seams, 80 connected owners and 26 independent face boundaries. The conserved quadratic separates by orthogonality. Put L = A⁻¹ Cᵀ C, with A the diagonal face areas and C the signed boundaries. On each positive eigenvalue k, completing the square gives oscillator frequency √(k(1−k/36)). With the above normalization

    H = W(q) + Σ eᵢ Nᵢ,     W(q) = qᵀGq/18,
    eᵢ = 2√(kᵢ(1−kᵢ/36)).

G is rational. Every difference of stationary prices is rational.

## Exact separation

Take the primitive integer polynomial P proportional to det(x²I − 4L + L²/9) / x². Its roots are ±eᵢ. The two square-free reductions give the following checks.

| Prime | Factor degrees | d and degree of gcd(P, x^(p^d)−x) |
| --- | --- | --- |
| 331 | 52 | 4 → 0, 26 → 0, 52 → 52 |
| 293 | 2, 25, 25 | 1 → 0, 2 → 2, 5 → 0, 25 → 50 |

The gcd counts roots in the finite field of size p^d, those with degrees dividing d. At 331 every proper divisor of 52 divides 26 or 4. At 293 the quadratic and two degree-25 factors exhaust the degree without repeats. See the [finite field test](https://flintlib.org/doc/algorithms/polynomials/irreducibility.html). The independent check reconstructs both reductions using right area weighting, modular elimination and 27 nonzero determinant arguments, enough to identify a degree-26 polynomial in x². It uses modular powering and Euclidean remainders. A damaged coefficient and x⁵²−1 fail the checks.

Irreducibility at 331 gives transitivity on the roots over the rationals. By [Dedekind's cycle theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf), some automorphism has cycles 2, 25, 25. For leading coefficient a apply the monic theorem to a⁵¹P(x/a). Both primes are coprime to a. The 25th power exchanges exactly two roots. Every automorphism respects negation, so they must be opposites. Conjugating by transitivity gives a separate flip for each pair.

Apply each flip to any rational relation r + Σ zᵢ eᵢ = 0 and subtract. Then 2zᵢ eᵢ = 0 for each i. Thus **1 and the 26 positive work quanta are linearly independent over the rationals**. The Lean file checks this subtraction given the conjugate identities and two scalar consequences. The modular check, group argument and physical identification are separate parts of the proof.

## What observers can infer

An eigenvalue of H fixes W and every Nᵢ. A rational auxiliary price change can only balance W, with each occupation unchanged. An isolated operation strongly commuting with H stays within each eigenspace. Orthogonal projection extends this to arbitrary mixtures and coherent sums of finite-number vectors, without any cap on occupation. Equality in mean is insufficient. Preserving only the energy distribution gives a statement about distributions.

* **OW-04.** A verified single quantum stays single under this hypothesis. Relative phases and packet identity remain free. The [two-copy detector](../../row_04/paired_receiver/README.md) asks more.
* **OW-13.** For the 81 starts of each [uniform release](../free_threshold/README.md), radiation adds no charged endpoint to the [stationary-price lists](../free_threshold/receipt.json) of 2,168 neutral and 1,714 positive patterns. With the companion resolved, every disconnected placement lacks at least one required local colour or weak report. For the seven extra placements allowed by pooling positive companions, each listed set of four sites has at most one weak per word. Some site has weak fraction at most one quarter, below 30%. Label probabilities read commuting sectors. Thus the radiation allowance for passing this disconnected test drops to **zero**, even when pooling. On a fixed energy space each transverse current changes an occupation and has zero compression. The [locality argument](../local_exit/README.md) therefore applies in every occupied sector. Its prohibited events have zero probability under its hypotheses. Sharp split alternatives remain on 59 neutral and 68 positive assignments. The fraction requirement is an additional identity test.
* **OW-14.** Keep the same 810 neutral assignments of the [closed comparison](../../row_14/common_rest/README.md) and inventory. The stationary-price enumeration applies even with arbitrary input radiation. Only assignment 461 reaches four contacts of clearance before testing connected triples. The lower at 0 has four colours within two contacts. Colour holder 1 has no second colour within two contacts, so it cannot join a connected triple of two colours and one weak member. No three connected product triples survive at that clearance. Earlier quantitative fractions require the original charge weights. The work comparison includes the companion.

## Finite resolution

The [examples](spectrum.json) try to supply +1/18 by lowering radiation, keeping one, two or three quanta on each side. Lines run from 1 to 26 by increasing work. With three, moving from (8,9,9) to (1,24,25) falls short by 0.00000020474009 to the precision shown. A mismatch tolerance of one millionth would accept that comparison. A tolerance of one ten-millionth would reject it. The script isolates roots with rational intervals and sorts floors in units of 10⁻²⁰. For each lower sum, neighbouring upper sums bracket the target whenever it lies in range. Differences of sums of n floored lines have error below n units. The lower bounds cover every pair at each tested equal count. No positive uniform resolution gap follows for unbounded occupation.
