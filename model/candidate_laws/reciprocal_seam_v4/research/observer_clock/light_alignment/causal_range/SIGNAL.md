# Can an observer transmit a choice in one count?

**Yes, under the specified release and readout.** The
calculated mean signed score exceeds .014 at π/4 and
.073 at π/8 on every directed active contact. These are
lower bounds with different error allowances. They do
not order the strengths of the two channels.

[Effect on the ruler](README.md) · [Calculation](signal.py) ·
[Checks](test_causal_range.py) · [Field convention](../joined/FIELD.md)

## Two tests

On an isolated [neutral contact](../../../../dynamics.py)
share one colour 4 with equal amplitudes at the sender
and receiver. The sender gives its component phase i or
−i. Both local populations stay fixed. After the registered
partial swap (I+i Swap)/(1+i), the receiver sees its
colour with probability zero or one respectively.
Erasing the phase gives one half. In a separate return
test start at the sender alone. With two visits, the
return probability is zero without a mirror and one with
an intervening phase −1 on the receiver's colour. These
are single-contact controls with supplied interventions.

For the charged test use the [same appointments](README.md)
and [return references](../return_field/README.md) with
either parked partner, no surcharge. Prepare a held −3
charge at sender i with the field in its placement minimum
and [memory signs](../joined/MEMORY.md) fixed. The reserve
above the controller base is at least 8192. This calibration
is separate from purchasing a low-energy trial. Draw one of
three Pauli axes uniformly and publish it before release.
Observer i chooses a fresh fair sign and prepares its carried
two-state label in that eigenvector. The label costs no
extra work in this construction.

Open all 6787 links for one count, then hold. Observer j
on the selected neighbouring contact reads the transported
axis on arrival, with the direct link's nominal rotation R.
Score its ±1 reading times the later disclosed input sign.
A miss or either switch refusal scores zero. No terminal
field selection is made. The receiver must have its result
or a local blank by the agreed stop, without receiving side
information about the choice. If the ideal flag switch
needs extra time or communicates through a controller,
the channel computation alone gives no local causal range.

## Excited occupations and finite work

Write H for the charged generator above the base and P
for the placement minima, Q = I−P. Then PHP = W+A with
0 ≤ A ≤ 6g, by the three-port bound on the link form.
A has diagonal g times the degree and hopping blocks
−g vₑ Rₑ with vₑ = exp(−‖αₑ‖²/2). The replay checks from
the [integer work bounds](../return_field/BOUNDS.md)
that 0 < W < .647 and neighbouring prices differ by at
most Δ = .08334 for all six preparations. These are the
actual programmed references. An arbitrary perturbation
of each reference within a wider price interval would
require another jump bound.

Bound ‖QHP‖² by ℓ. For incoming writes e,f at a common
endpoint take their signed displacements aₑ,a_f including
the direction. The block of PHQHP contributed by this
pair is

    g² vₑ v_f (exp(aₑ·a_f)−1) Rₑ† R_f.

This follows by subtracting the vacuum overlap from the
full displaced-state overlap. Sum absolute coefficients
by starting address and take the maximum. The scalar
majorant is symmetric, so the maximum row sum bounds
the norm. The resulting ℓ is below .16754 or .04189 at
the respective rates. This includes every occupation
of all 1677 oscillators.

For a unit input in P the excited component at time t
has norm at most t√ℓ by integrating its equation with
the Q block propagator. Inserting that bound in the
vacuum equation gives error at most ℓ/2 at t = 1.
Both diagonal evolutions are unitary and the off-diagonal
coupling is bounded.

In a fixed total-energy fibre the
[positive switch](../interchange/WORK.md) projects onto
the affordable part of H. The omitted projection commutes
with the evolution. Its norm on P is at most
b = (.647+6g)/8192 since the occupation term kills P.
With P at both ends its contribution is at most b².
Every final held minimum is affordable and the terminal
projection preserves P. The excited output norm is at
most √ℓ+b. These estimates apply also to the evolution
without a reserve cutoff by setting b to zero. A mixture
over allowed totals preserves the score bound.

## How close is the vacuum transmission to the direct turn?

Remove W with a symmetric product. Put X = −iW, Y = −iA
and S(t) = exp(tX/2) exp(tY) exp(tX/2). Conjugating
S′S†−X−Y by exp(−tX/2) gives

    Y − exp(−tX/2) Y exp(tX/2)
      + (exp(tY) X exp(−tY) − X)/2.

The linear terms cancel. Integrating the two second
derivatives bounds the norm by t² times
‖[X,[X,Y]]‖/8 + ‖[Y,[Y,X]]‖/4. Integrate once more
against the exact unitary to obtain factors 1/24 and 1/12.
Multiplication by a price difference on each hopping
block bounds the first and second W commutators by 3gΔ
and 3gΔ². Commuting with A−3gI costs at most 6g.
Thus the amplitude error is at most

    3gΔ (Δ/24 + 6g/12).

The outside factors are scalar endpoint phases. Drop
the common central phase and use powers one through ten
of A/g−3I for the off-diagonal blocks of exp(−iA).
Each power is Hermitian. Take its adjoint for reverse
travel before multiplying by (−ig)ᵏ/k!. The scalar
exponential integral remainder is at most (3g)¹¹/11!.
Include 3g × 8 × 10⁻⁹ divided by the shortest nonzero
measured direction for the [angular error](../joined/FIELD.md).
Zero directions use the prescribed identity rotation.

## What can the receiver infer?

Undo R in the readout frame. Let Mₖ be the spin transfer
matrix for each orthogonal unobserved terminal result k
at j. Write Mₖ = tₖ I + Lₖ with tr Lₖ = 0. The mean score
for the six inputs is

    Σₖ Σₐ tr(σₐ Mₖ σₐ Mₖ†)/6 = Σₖ (|tₖ|² − ‖Lₖ‖²_HS/6).

Conjugation by the three axes preserves the identity
and reverses each Pauli component twice. A sign-blind
preparation has score zero. From the vacuum polynomial
take the minimum aligned magnitude r and maximum
traceless norm s in Hilbert-Schmidt units divided by √2.
The operator error δ bounds both corresponding changes.
Include the entire excited output with its worst sign.

    score ≥ max(0,r−δ)² − ((s+δ)² + (√ℓ+b)²)/3.

| g | r above | s below | δ below | Trials per direction |
| --- | ---: | ---: | ---: | ---: |
| π/4 | .44518 | .01224 | .16194 | 605000 |
| π/8 | .33741 | .00089 | .04060 | 22300 |

Using the rounded score floors .014 and .073, threshold
the sample mean at half the floor. For independent
scores in [−1,1] Hoeffding bounds either error by
exp(−n floor²/8). The table allows both tails over
13574 directions at family risk .01 for one rate and
one preparation. No such sample was taken. The
calculation uses floating point for the vacuum powers
and field modes. The analytic truncation, direction and
reserve allowances are explicit. Machine roundoff is
not interval certified. A separate dense check evolves
three coupled positions with noncommuting turns and a
finite oscillator and evaluates the six input scores.
