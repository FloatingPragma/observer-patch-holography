# A frequency forecast without the field label

**On nine paths the local readings predict the reserved splitting in
all 108 settings.** A two-site cell works in 36 cases. The other 72
require a longer description in this test. Four-site patterns give a
crossing with two possible currents. The six-site construction has
only one complete measured cell.

[Rates and held comparisons](blind_gap.json) · [Calculation](blind_gap.py) ·
[Independent replay](test_blind_gap.py) · [Check the current](gap_current.md) ·
[All settings](mass_table.md)

## 2a · Read the transfer from probabilities

Use the [eight-site paths, preparations and observers](spatial_gap.md)
on Level 202 r13952, seed 2026120202, shot 0, release
`20261203-electric-seams-v1`. The [input file](spatial_inputs.json)
pins the mounted manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are new simulated follow-ups. Every holder counts the same two
matched continuing visits on its own record, waits included. Label
the eight positions 0 through 7. On each fresh launch retain the
electric writes coherently. Count all misses. Supply relative signs
at launch and the two-site terminal analysers. Keep the field profile,
its label and the temporal ports away from the inversion.

The two visits restrict the outputs 1,2 to inputs 0…3, outputs 3,4
to inputs 2…5 and outputs 5,6 to inputs 4…7. Assume a single coherent
linear transfer on these inputs. Read its 24 possible entries up to
one common phase with **70 probabilities**.

1. Launch each input separately. Record the four relevant probabilities
   for each output. These give the squared magnitudes.
2. Within each output row, for each adjacent pair of contributing
   inputs launch the normalized sum with relative phase 1 or i. For
   amplitudes a,b and D=(|a|²+|b|²)/2, the rates give
   a* b = (p₁−D) + i(D−pᵢ). This connects the four entries by three
   relative phases.
3. Connect each pair of consecutive output rows with the same two
   projections on a single sharp input that reaches both. For the second
   setting the analyser bra has coefficients (1,i)/√2 and its ket has
   coefficients (1,−i)/√2. The receipt
   uses the first shared input. This adds five relative phases. Check
   the modulus of every reconstructed product before using its angle.

The 23 comparisons form a tree, so one common phase remains free. In
particular a common additive energy per lower is undetectable.
Misalign one terminal row by .4 radians on the first setting. All
sharp and within-row rates agree, while the predicted splitting changes
by more than .05 radians. Removing one relative coherence fails the
modulus check. A calibrated reference across outputs is essential.

## 2a · Find the shortest compatible pattern

For n=2,4,6 in that order let R repeat an n-component input through
the eight sites. Seat i takes component (i−1) modulo n, multiplied by
\((-1)^{\lfloor(i-1)/n\rfloor n/2}\). This fixes one sign convention
per two-site step. With T the six reconstructed rows, let M consist
of the first n rows of TR. Require TR to agree with the repetition
of M at the six outputs and require M to be unitary to tolerance.
For n=6 the repetition test is automatic. The finite experiment then
tests a six-component unitary and a held beat. It cannot establish
the continuation of the pattern past these seats.

Use the smallest compatible n. Project M onto its nearest unitary by
polar decomposition. Predict the smallest circular distance between
two eigenangles, counting multiplicities. This difference is invariant
under a common phase. Independently compare the four temporal ports
recorded on the same preparation. As in the [spatial comparison](spatial_gap.md)
the full beat is |atan2(c−d,a−b)|. These are reserved comparisons from
the same simulation, with supplied mode selectors. The rule was
developed with knowledge of the family of periods.

| Inferred n | Settings | Full splitting at f=−1 or −2 | At f=0 or −3 | Current at the comparison |
|---|---:|---:|---:|---|
| 2 | 36 | .05001720 | .15004259 | zero for each branch |
| 4 | 36 | unresolved | unresolved | opposite current eigenvectors |
| 6 | 36 | .01664773 | .04935398 | zero for each branch |

Angles are radians per two continuing records. The same 12 active
settings occur on nine paths, with six distinct source groups. The
[cut measurement](gap_current.md) tests which selected branches have
zero group velocity on the repeated guide. At a crossing it matters
which combination of the two branches was prepared. A zero split
alone cannot identify a stationary particle. The nonzero splittings
also do not fix an absolute energy zero.

## Error allowance

Allow ε=10⁻⁸ absolute per raw rate with independent worst signs. All
amplitudes on the support exceed .49 even after the allowance. Magnitude
errors are below 2ε. Each complex product error is at most 2√2 ε.
Normalizing to unit modulus costs at most twice that divided by .49²,
below 24ε. Along a tree path of at most 23 edges, telescoping unit
factors bounds each entry error by 560ε in one common gauge.
Thus the Frobenius error on M is at most
ρ=√(24 ceil(8/n))·560ε. The repetition residual in operator norm
is at most (1+√ceil(6/n))ρ on a valid pattern. Every shorter rejected
pattern misses by more than .0203, against at most .00015 tolerance.
The allowed singular-value error is ρ.

Given a true unitary cell, its Frobenius distance from the polar
estimate is at most 2ρ by nearest-unitary optimality. To see why
this controls the smallest gap, expand the squared distance in the
two eigenbases. It is the sum of squared chord distances weighted by
squared overlaps. Those overlaps form a doubly stochastic matrix,
hence a mixture of permutations. Some matching has total squared cost
at most 4ρ². Every matched angle then changes by at most 2 asin ρ,
including at a degeneracy. The smallest circular separation changes by
at most 4 asin ρ, below .00022 radians for every tested n. Add the
independent port tolerance. These are error budgets on a specified
apparatus. No physical sampling precision or uniqueness among longer
continuations is assumed.
