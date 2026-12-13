# What happens to the electric work on a loop?

**The pair stays adjacent, with the original odd sign, while the mean electric work grows without bound.** The alternating pivot schedule gives a direct counterexample to identifying these two observations with a complete energy balance.

[Physical circuit and integer calculation](winding.py) · [Readings](result.json) · [Checks](test_release.py) · [Fixed interaction](../pivot_static/README.md)

## What the six holders compare

On the [verified Level 1 graph](README.md#the-release) use the six contacts around 4–7–6–9–11–8–4. Initially all clockwise readings are zero. Hold three compensating colours at 0, 3 and 1 along 4–0–3–1 with successive outward readings −3, −2, −1. Put a double at 4, open it against the vacancy at 7, and park every unused contact. Only the six variable links enter the work comparison.

Number the ring seats 0 through 5 starting with holder 4. In one period offer the pivot at each odd seat, then each even seat, in increasing order within each list. On adjacent pairs the alternatives of distinct pivots in one list are disjoint in the occupied edge, even though the physical contacts overlap. Use repeated fresh launches. At a chosen stop the holders compare outward readings in opposite directions, square one per link, and form W = Σ f²/18. On separate launches measure the exchange sign. The counts label completed operations. No clock rate or work supply is inferred from the order.

| Periods | Mean W, bare | Mean W, one electric phase per period | Odd with phase |
|---:|---:|---:|---:|
| 0 | .25000 | .25000 | 1 |
| 2 | 1.15625 | 1.15279 | .99525 |
| 8 | 7.16550 | 5.98148 | .87231 |
| 32 | 102.08442 | 4.08804 | .74429 |
| 64 | 403.58565 | 3.78361 | .58953 |

The phase trial applies exp(−i Σ f²/108) after a complete period. The scale is [inherited](../../../reciprocal_seam/SPEC.md#declared-construction) and the timing is supplied. There are no face operations. The receipt continues through 512 for this trial. Finite observations alone prove no uniform bound for it.

## An exact reduction for the bare schedule

Let j be an integer with occupied edge j modulo six and lower label at side s = 0 or 1. The lower sits at j+s and the upper at j+1−s, modulo six. Put d = j+s. With contacts numbered from zero the electric readings are

    fₖ = 3 floor((d+5−k)/6),     Σ fₖ = 3d.

The two initial orders give j = 0. A switched pivot moves the occupied edge by one and flips the side. The lower either stays put or moves by two, adding the signed three on exactly the two links traversed. This proves the formula inductively. Conversely the recorded links and order recover j. Unfolding adds no stored winding label. A compensated exchange of the two labels keeps j fixed and flips s.

The half turn has stay coefficient a = (1−i)/2 and hop coefficient b = (1+i)/2. The two initial orders evolve with equal magnitudes and opposite signs at each j, since each hop flips s and the parity of j. Track one launch side, equivalently absorb a factor (−1)ʲ in the odd exchange basis. The first list mixes edges (2ℓ,2ℓ+1), the second (2ℓ+1,2ℓ+2). The replay uses integer real and imaginary numerators with denominator 2²ⁿ after n periods. A second calculation uses the complete three-holder circuits on six physical links with no unwrapped index.

## A bound for every period

With cell ℓ = floor(j/2) and Fourier variable k, the two-component matrix for one period is

    U(k) = [[a, b exp(−ik)], [b exp(ik), a]] [[a,b],[b,a]].

Its determinant is −1. The eigenvalues of iU are exp(±iθ), where cos θ = (1−cos k)/2. Parseval gives the mean square cell as the average squared norm of the first column of ∂ₖ(iU)ⁿ. Both columns have equal derivative norms by the conjugate-column form of SU(2). In the instantaneous eigenbasis the diagonal derivatives have magnitudes n|θ′| and the off-diagonal terms can only increase the squared matrix norm. The degeneracy at π has measure zero. Hence

    E[ℓ²] ≥ n² average(θ′²) = n² (1−1/√2).

Indeed θ′² = 1−2/(3−cos k), and the integral follows by substituting tan(k/2). Cauchy gives W ≥ d²/12. Write d = 2ℓ + δ with 0 ≤ δ ≤ 2. Completing the square gives d² ≥ 2ℓ²−4, so

    E[W] ≥ max(0, n² (1−1/√2)/6 − 1/3).

The leading growth is even sharper. Divide the derivative by n. For fixed nondegenerate k its off-diagonal entries in the eigenbasis tend to zero, while its norm is bounded by the product rule by the norm of U′. Thus E[ℓ²]/n² tends to 1−1/√2. With r the remainder of d modulo six, the link formula gives W = (d²+r(6−r))/12. Consequently E[W]/n² tends to (1−1/√2)/3.

No conserved finite total of the form W plus a correction bounded below can account for this schedule over all periods. Switching work, different field evolution or a different operational energy would change the premises. The result concerns this ordered sequence on the six contacts only.
