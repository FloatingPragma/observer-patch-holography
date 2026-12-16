# What must the field contribute to an affordable charge?

**On every successful .2135 purchase the two field
alternatives must interfere.** Reversing their relative
sign can make the same credit fail. The [comparison](README.md)
uses all 1677 oscillators, including occupations above the
available price. This argument concerns the full-rate
preparation without the seven increments.

[Bounds](gap.py) · [Replay](experiment.py) ·
[Scalar identities](FieldRecord.lean) · [Dense check](test_field.py)

## Excluding a charge entirely in the excited field

Use H = W + N + T from the [paid field](../energy_ports/FIELD.md).
P selects the minimum of the field at the charge placement.
Q = I − P. All prices use angular units per matched count
above the controller base. Start with nominal rotations.
Apply the [scalar bound](../return_field/BOUNDS.md) to the
norm of the spin and occupation column at each address.
Each transported difference costs at least the squared
difference of these norms times g = π/4. The smallest
held price at each address over the parks and references,
less .0002, gives the scalar floor .14728819 rounded down.
Thus H ≥ .147 + N, including the occupation cost in full.

In Q split off L, the one-quantum columns of the three
slowest modes. Their frequencies are .0538383, .0546416
and .0552753 to the displayed precision. Call the rest R.
With s = .0538, all columns in R pay at least
min(2s,.091) in N. The fourth frequency exceeds .09138.
To prove QHQ ≥ .222 put d = .222 − .147. On R the excess
over .222 dominates N − d > 0. Completing the square,
it suffices to check on L

    LHL − B† (N−d)⁻¹ B ≥ .222,       B = RHL.

For each signed write a from i to j use v = exp(−‖a‖²/2).
On the three one-quantum columns its compression is
v(I − aₛ aₛᵀ), with aₛ the first three entries. This
follows by taking the one-quantum terms of the displaced
creation formula below. Keep the vacuum hopping matrix,
including its spin rotations, on each slow component.
Deduct gv‖aₛ‖² at each endpoint by twice the product
bound. Add W and s. This bounds LHL from below.

## Paying for the omitted occupations

A displaced quantum of type l has vector
(bₗ† − aₗ)|a⟩, where |a⟩ is the normalized coherent
column and bₗ† creates one quantum. In the squared
(N−d)⁻¹ norm of the sum over inputs allow 1+.17 times
the creation cost and 1+1/.17 times the scalar cost.
This is the square identity `splitCost`.

For the scalar term keep the hard one-quantum amplitudes
and use the least price 2s on all higher terms. With
r = ‖a‖², the resulting diagonal penalty at each input,
summed over its links, is

    3g² ‖aₛ‖² v² [ Σhard aₘ²/(θₘ−d) + (exp(r)−1−r)/(2s−d) ].

The factor three counts the largest number of inputs
to any one destination. The slow one-quantum and vacuum
outputs lie outside R.

For the creation term at each destination collect the
incoming signed packets |a⟩ − v|0⟩ for each l into fₗ,
including −g, the spin turns and the respective input
amplitudes. The subtraction removes exactly the part
that creation would send to L. Put c = d − s. Then

    ‖Σₗ bₗ† fₗ‖²_(N−d)⁻¹ ≤ Σₗ ⟨fₗ, (1+nₛ)/(N−c) fₗ⟩.

At a fixed output occupation use Cauchy with coefficients
equal to the square roots of its three slow counts. Their
squared sum is the total slow count. Removing the created
quantum leaves nₛ slow quanta, so the numerator is 1+nₛ.
The removed price was at least s. This accounts for
different slow inputs reaching the same output.

The single-quantum weights on the right are 2/(θ−c)
for the slow modes and 1/(θ−c) for the others. At total
occupation m ≥ 2 bound the numerator by m+1. For an
ordered list of m mode frequencies Jensen gives

    1/(Σ θᵢ−c) ≤ Σ 1/(θᵢ−c/m) / m² ≤ Σ 1/(θᵢ−c/2) / m².

Apply this to each squared amplitude before expanding
the coherent sums. For signed incoming vectors a,b at
one destination the resulting cross factor at order m is

    (m+1) (a·b)^(m−1) Σₖ aₖ bₖ/(θₖ−c/2) / (m m!).

Multiply by the two vacuum factors, g² and the product
of adjoint and forward spin turns. The signs in a·b
matter. The bound is on the form, with no entrywise
ordering of these cross terms. Sum through order six.
With ρ the largest squared write norm, the tail from
m = 7 is at most

    9g² exp(ρ) ρᵐ (m+1) / [m! (ms−c)].

Here (m+1)/(ms−c) decreases. Bound each remaining star
by three times its diagonal sum and count each input
at most three times. This argument leaves one common
matrix for all three slow columns.

## Returning to the full price

Use a [sparse square check](../joined/FIELD.md) at
.222 with margin .00008. The residual is below .0000037
and the tail including the creation allowance is below
3.5 × 10⁻¹¹. On Q take one quarter of this lower bound
and three quarters of .147 + N. Then

    QHQ − .192 ≥ .75 (N − .035).

Eliminate Q against P with the [occupation sum](../blank/BOUND.md)
at cut .035, dividing its penalty and tail by .75.
The square check at .192 has residual below .0000040
and tail below 5.1 × 10⁻¹² at the same margin.
Deduct the .00006 direction allowance once from each
nominal conclusion. This gives .22194 on Q and .19194
on the whole system. The [upper trials](../energy_ports/FIELD.md)
give the other endpoints independently.

## Probability of a refusal after the sign

Let C = QHP. The [incoming overlap calculation](../causal_range/signal.py)
bounds ‖C‖² by K = .16754 from absolute row sums for
any spin turns here. The exact cross kernel of C†C for
two inputs to a destination is g² vₐ vᵦ (exp(a·b)−1)
times the product of spin turns. A third square check gives

    PHP − C†C ≥ b P,      b = .2085.

Allow .00006(1+2√K+.00006) for the change in PHP and
the two cross factors before checking the nominal matrix.
The residual is below .0000051. These formulas use
the stated work unit throughout.

Write A for the spectral projection of H at or below
h = .2135. Let PHP ≥ vP and QHQ ≥ uQ, both v,u > h.
A has finite rank since the number of positive-frequency
modes is finite and the hopping and static terms are
bounded. In its range take a unit eigenvector ψ of APA
with eigenvalue p and put q = 1−p. Neither can vanish
by the two floors. Even if ψ mixes energies,

    ⟨Pψ,Hψ⟩ = p ⟨ψ,Hψ⟩ ≤ ph

because H preserves A. The corresponding Q expression
is at most qh. With a = ⟨Pψ,HPψ⟩/p, Cauchy therefore gives

    p(a−h) ≤ √(pq) √(a−b),      q(u−h) ≤ √(pqK).

The ratio (a−h)²/(a−b) increases for a ≥ v > h > b
by `odds`. Hence q ≥ t/(1+t) with t = (v−h)²/(v−b),
and p ≥ w/(1+w) with w = (u−h)²/K. The latter bound
also holds at .218 without using v. At .218 allow
q = 0 separately. The minimum flag then has probability
at least .0000926 in every accepted input.

The positive switch implements A(2P−I)A on the
continuing branch. The loss on an eigenvector is
4p(1−p). Its minimum on the certified interval occurs
at an endpoint. This proves the refusal bound on every
accepted superposition and mixture. Randomizing between
the sign and omission gives half that loss, the result
of erasing the coherence between the two flags before
the credit check. A read of the work store is unnecessary.

The [independent calculation](test_field.py) compares
two slow oscillators and one hard oscillator with the
Schur bound in a finite number basis. It checks the
cross kernel directly and tests the sign bound on a
window containing distinct prices. The Level 4 mode
calculation and sparse checks use floating point.
The residual, tail and direction allowances do not
enclose all floating point errors.
