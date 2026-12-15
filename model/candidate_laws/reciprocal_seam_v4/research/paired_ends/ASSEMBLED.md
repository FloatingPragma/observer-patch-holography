# Can short readings bound a frequency that takes 2ⁿ counts to see?

**2a · Yes, for a specified path.** L and R leave every
contact active. L loads one internal position on a fresh
copy in the uniform spatial mode. R tests the next
position after one matched continuing count. R accepts
either spin and counts every other outcome as a miss.
The comparison covers every forward edge, with the
four [planned spin inputs](PLAN.md#can-one-count-replace-the-long-wait).
It needs individual access to the ports, identical rest
generators on the copies and the common store price.
It needs no coherent preparation across the internal path.

The [reader](assembled.py) sees only these counts in path
order. It bounds both lowest positive rest prices in radians
per count. The other column uses a changed contact rule.
When the two neighbouring near contacts are active, a far
contact grows by half. This preserves the routing, reflection
and every isolated calibration.

| Pairs | Original path | Changed path |
| ---: | ---: | ---: |
| 8 | .001144 to .001161 | .0000794 to .0000802 |
| 16 | (4.44 to 4.55) × 10⁻⁶ | (1.20 to 1.23) × 10⁻⁸ |
| 32 | (6.70 to 7.02) × 10⁻¹¹ | (2.76 to 2.89) × 10⁻¹⁶ |
| 64 | (1.52 to 1.68) × 10⁻²⁰ | (1.46 to 1.60) × 10⁻³¹ |
| 128 | (7.86 to 9.53) × 10⁻⁴⁰ | (4.06 to 4.85) × 10⁻⁶² |
| 202 | (3.94 to 5.33) × 10⁻⁶² | (1.90 to 2.52) × 10⁻⁹⁷ |

Each original interval includes the [long-delay reading](README.md).
The two rules separate at every depth. One count is the
duration per trial. The 7,152 marginals cost 1,965,926,790,463,488
synthetic trials in total. The replay draws binomial totals.
These are neither archived sphere readings nor a calibration
of the charged excitation in laboratory units.

## From the counts to the assembled contacts

Order the ports L₀, R₀, L₁, R₁, … . Assume that after
subtracting the common store price, H is Hermitian with
only nearest-neighbour blocks, each an arbitrary complex
two by two matrix, and ‖H‖ ≤ .8. The two scalar laws obey
this bound since their row sums in magnitude are at most
π/4. The path alternates banks. The even part of the one-count
propagator therefore vanishes between neighbours. Up to
a common phase their transfer block is J = (sin H)ᵢ₊₁,ᵢ.

For the four preparations |0⟩, |1⟩, (|0⟩+|1⟩)/√2 and
(|0⟩+i|1⟩)/√2, the probabilities determine J†J. Its
diagonal entries are the first two probabilities. Write
c for their average. The real and negative imaginary parts
of the upper off-diagonal entry are the last two probabilities
minus c. Hence the eigenvalues are c plus or minus the
Euclidean length of the three differences from c using
readings one, three and four.

For N = 2³⁸, let r² = log(2 × 8192/.01)/N. Simultaneously
for all settings the empirical frequency f satisfies
|√f−√p| ≤ r with probability at least .99 for their
respective true rates p. Indeed each binomial tail at q
costs at most exp(−N D(q‖p)). Jensen applied to the
square root likelihood ratio gives D ≥ −2 log Σ√(qp)
for the two outcomes. This bounds the sum of their
squared differences of square roots from above by D. Apply the
two tails and a union bound.

Thus the largest of 2r√f+r² over the four settings, plus
10⁻¹⁰ for numerical error, bounds each matrix input error E.
The diagonal error is at most E and the off-diagonal
error at most 2√2 E in magnitude. Widen the two eigenvalues
by (1+2√2)E and take square roots to enclose both singular
values of J. The replay refuses an unresolved lower limit.

On a path one can choose a local spin frame at each
successive vertex to make every J positive by polar
decomposition. There is no loop constraint. This unitary
change leaves all prices invariant. Fit any scalar path G
tensored with the spin identity, also of norm at most .8.
The largest distance from a predicted neighbour entry of
sin G to either observed singular limit bounds every
corresponding block error by ρ. This uses the scalar form
of the trial and the positive frames for the unknown path.

Write δ for the largest edge block difference between H
and G in those frames. Then ‖H−G‖ ≤ 2δ by the two directed
shifts. Telescoping the powers in sin X−X gives

    δ ≤ ρ + (cosh(.8)−1) ‖H−G‖ ≤ ρ + .675 δ.

So every contact differs from its trial by at most ρ/.325.
The trial uses ten corrections toward the interval centres.
The bound charges the final residual, including a further
10⁻¹⁰ numerical allowance. It needs no convergence assumption.
The [tests](test_assembled.py) check direct propagation and
a path with spin mixing and unequal prices. The numerical
allowances are sensitivity margins, without a formal proof
of the floating point errors.

## From contacts to both slow prices

Let [a,A] and [b,B] bound all singular values on near
and far contacts respectively, with 0 < a ≤ A < b ≤ B.
Group the banks again. The positive prices are the
singular values of the block lower bidiagonal matrix T
with these near and far blocks. Write K = T⁻¹.
For i ≥ j, Kᵢⱼ is an inverse near block followed by
i−j successive products of a far block and an inverse
near block, with alternating signs. Thus

    (b/A)^(i−j)/A ≤ σ_min(Kᵢⱼ) ≤ ‖Kᵢⱼ‖ ≤ (B/a)^(i−j)/a.

The right hand side extended to all entries is a scalar
outer product. Its norm bounds ‖K‖ by applying it to the
vector of input block lengths. With x = a/B the reciprocal
gives the lower price bound

    a x^(n−1) (1−x²)/(1−x^(2n)).

For the upper price bound cut at s = n/2. Keep the rectangle
i ≥ s > j. It factors through the two spin ports at s.
The right factor is the row of blocks Kₛⱼ. The left factor
stacks the products from s through i, starting with the
identity. The smaller nonzero singular value of each
factor is bounded below by the square root of the sum
of the squared block minima, by its two by two Gram
matrix. Multiply the two estimates. Compression cannot
increase the second singular value of K. Summing the
geometric series and inverting gives, with y = A/b,

    A y^(n−1) (1−y²)/(1−y^n).

Both lowest prices lie between these bounds. All other
prices are at least b−A by treating the near blocks as a
perturbation of the far shift. The replay rounds contact
limits outward to billionths and uses rational arithmetic
for the price bounds before display.

## Which disturbances evade the reader?

At n = 202 set ε = 2⁻⁶⁴ per count. Add +ε on L and −ε
on R. The added term anticommutes with the original H,
so the lowest positive price changes from m to √(m²+ε²).

In a separate control keep the bank prices equal and
close the path with a block −εI from the last R to the
first L in T. The generator remains off-diagonal.
For the original scalar contacts of strength h = π/16
and −2h, solve Tz = w backwards. Then

    zᵢ = 2^(i+1−n) z_last − Σ_{j>i} 2^(i−j) wⱼ / h,
    (h 2^(1−n)−ε) z_last = Σⱼ 2^(−j) wⱼ.

The geometric vectors have squared norm below 4/3
and the strict shifts have weights summing to less
than 1/h. The reciprocal of

    (4/3) / |h 2^(1−n)−ε| + 1/h

bounds the changed minimum from below. Both controls
raise the price above 4 × 10⁻²⁰. Both change the generator
by only ε in norm. Integrating the difference of the
propagators bounds the change in any one-count event
probability by ε, using pure state trace distance. Even
the joint outcome distributions of all trials differ
in total variation by at most 0.000107 by telescoping
the trials. The controls show why the common price
and exact path must follow from the construction.
One-count agreement cannot establish those premises.
