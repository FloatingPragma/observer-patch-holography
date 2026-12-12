# Can a selected pair of lines supply the lapse?

Selecting a single sharp frequency at each end avoids the
[mixture problem](README.md#is-there-a-clock-at-that-frequency).
For the three measured gains it still fails as an **exact** clock
identification. This includes phase lines of the finite free wave and,
separately, the finite spacings of the Gaussian cap modular flow.
A noisy comparison or a limiting effective clock needs its own bounds.

[Exact checks](lines.py) · [Results](lines.json) · [Tests](test_gain.py)

## A finite arithmetic test

Suppose a centre and a shell use two positive angular frequencies in one
common time parameter. A common conversion to seconds cancels. Test the
specific identification of their ratio with q = √(J/a), using the same
clock convention on both. A different unknown conversion at each end
would supply a further parameter.

* For the [registered free step](../../../../SPEC.md#electric-seams),
  the nonzero dynamical eigenvalues λ of K are algebraic because the
  incidence and weights are rational. Each mode obeys
  2 cos φ = 2−λ/9. Therefore exp(iφ) is algebraic. The same holds
  for finite sums and differences of phase lines with rational
  coefficients, allowing any resolved whole turns.
* For a [Gaussian cap](../../cap_response/BOUNDS.md#the-cap-alone)
  under c4 and c5, the finite covariance is algebraic in dimensionless
  units. The positive frequencies of the conserved quadratic form are
  square roots of λ(1−λ/36). Projections onto algebraic subspaces,
  square roots of positive matrices and conditioning by the total flux
  preserve algebraicity. The symplectic eigenvalues ν therefore are
  algebraic. For a mixed mode the modular gap ε satisfies
  exp ε = (ν+1/2)/(ν−1/2), algebraic. This concerns discrete gaps on
  the fixed central leaf with algebraic probe definitions. Pure modes
  have no finite gap of this kind.

For either comparison let α be the algebraic exponential associated
with the reference line, and β the one associated with the second.
The claimed frequency ratio requires β to be one value of α^q.
For α distinct from 0 and 1 the
[Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)
excludes this for every irrational algebraic q. If a resolved phase is
exactly 2πn with n nonzero, use base −1 and exponent 2nq instead.
An unresolved constant trace cannot serve as a hand.

All three Level 2 squared gains (191/192, 159/160, 153/160) have
nonsquare reduced denominators. The same is true of the three measured
rim optima on Level 202. For the full-chart prediction the weights
1, 1 and 5 give q² = 1−a/(5·2⁴⁰⁵). The denominator retains exactly
405 factors of two. This conclusion uses the fixed census and is
independent of the distant enrollment. No actual Level 202 line spectrum
is inferred from the short record. The argument would permit a rational
ratio such as 1/2 between a fundamental and its second harmonic.

## Is the discrepancy resolvable?

For the complete Level 2 survey we can go further. Check **all 8,649
ordered pairs** of positive principal phases, even lines invisible to
the selected receivers. The absolute differences between a phase ratio
and the required q exceed 29, 19 and 1 millionths respectively for the
three faces in order. These are lower bounds on ideal separations.
Instrument uncertainty in the ratio must be below the relevant gap to
resolve the distinction.

The replay builds the exact characteristic polynomial of a common
integer multiple of CᵀC A⁻¹. After removing one zero root it has degree
93. Numerical estimates propose 93 disjoint rational intervals.
Opposite polynomial signs at each pair of endpoints prove coverage.
The first ten and eleven terms of the alternating series for
18(1−cos φ) bound it on [0,2] and certify the phase intervals.
Rational comparisons check every ratio against its margin.
Even substituting the step-difference frequencies √λ, or the ground
frequencies √(λ(1−λ/36)), gives no equal pair on this chart. These
latter two checks use the root intervals directly.

The exact obstruction covers matched phase clocks or matched modular
gap clocks. Products involving differently calibrated generators,
moments, transient detector times, emergent matter clocks and changes
of time standard are separate comparisons. The effective static
proper lapse remains unmeasured.

From the repository root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain.lines
~~~
