# What can two charged contacts tell us about depth?

**At 1207 and 1197 a static extension by one direction
predicts the same two electric fluctuation ratios as a
screen with memory.** Both descriptions predict the
interference of an outgoing charge with its return. Coupling
a signal to neighbouring layers changes the second arrival.
The static extension therefore has a specific use and a
separate test of its limits.

[Design](PLAN.md) · [Prediction](readout.py) ·
[Charge test](CONTACT.md) · [Controls](screen.py) ·
[Checks](test_readout.py) · [Finite identities](Depth.lean)

The [surface survey](../bearings/README.md) tests a
different construction. It groups the slow electric
responses by their measured frequencies and reconstructs
a closed surface from their signed overlaps.

## What the two observers compare

Use the [matched pulse experiment](../pair_source/PULSE.md)
at 1207–1204 and 1197–1189 on the registered Level 4 chart,
release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The archive supplies the wiring. All releases here are fresh
calculations on the separate [continuous field proposal](../../../../openwave/joint_field/ACTION.md).
The registered v4 rule is unchanged. Each receiver counts
its own matched field comparisons after a release. The
calendars, electrical gains and ability to repeat an
appointment are supplied. The count has no assigned proper
duration.

At each contact compare a full electric write and an omission
on independent copies with the same incident law. Hold
the charges after the write. Divide the difference of the
means by the signed change on that link. Call the release
column u, the average of the release and first following
columns v, and the normalized report at the writing link
after n comparisons xₙ. On fresh copies with no write and
the specified pure c5 fluctuations compare the variance
of v · E with that of u · E. The v measurement combines
eleven compatible electric reports. A [closed charge path](CONTACT.md)
recovers the same ratio locally.

| Contact | Screen steps alone | One added direction | Higher bound estimate | c5 |
| --- | ---: | ---: | ---: | ---: |
| 1207–1204 | .436451 | .396121 | .388966 | .396121 |
| 1197–1189 | .427423 | .393772 | .387627 | .393772 |

These are predictions for specified families of static
readers. The comparison of variance ratios cancels a
separate overall gain at either receiver. The c5 calculation
uses the oscillator preparation independently of the return
filter. The prediction uses knowledge of that preparation.
Agreement tests the reconstruction on this construction.

## A local extension of the screen

Write B = C A⁻¹ᐟ²/3 for the oriented face incidence with
the registered areas. The two measured steps of the free
field are p′ = p−BᵀE and E′ = E+Bp′. The first electric
difference is (I−BBᵀ)u. Define T = I−BBᵀ/2 on links and
S = I−BᵀB/2 on faces. Then v = Tu and BᵀT = SBᵀ.
The [frequency certificate](../pair_source/PULSE.md)
puts each eigenvalue t off the normalized constant face
axis in [1/3,799/800].
Conjugating S by the square root of the areas gives
I−A⁻¹CᵀC/18. Its row sums are one. Distinct faces have
nonpositive incidence products and the diagonal bound in
the certificate gives nonnegative weights. This is a local
average on the two-dimensional face chart.

Consider the following specified class. Each application
of S comes with one independent nearest-neighbour step
uniform over the 2d directions of an integer lattice. For
d = 0 stay on the original sheet. Inject the face contrast
Bᵀu at the origin, add the reports on return to that sheet
and use the same contrast to read them. Equivalently solve

    w(z) = 1[z=0] Bᵀu + S average(w at neighbours of z).

This equation names a reconstructed array of comparisons.
The source is orthogonal to the constant face mode. On this
subspace the step has norm at most 799/800, so the sum
converges and gives the unique bounded solution there.
An analogous sum gives the response to Bᵀv. On an axis
of T with eigenvalue t below one put λ = 2(1−t). The
reading per squared component of u is

    g_d(t) = λ Σₙ P_d(return after n steps) tⁿ.

The v reading has the additional factor t². All g vanish
on the kernel of Bᵀ because the input contrast vanishes.
The screen alone gives g₀ = 2 on every other axis.
For one direction return after 2j steps has probability
aⱼ = binomial(2j,j)/4ʲ. Thus

    g₁(t) = λ/√(1−t²) = √λ/√(1−λ/4).

In this case each face mode at depth z equals its surface
value times [t/(1+√(1−t²))]^|z|. Substitution verifies both
the recurrence and the source jump. A receiver can compute
a profile indexed by depth from the two-dimensional input.
The scale of z as a physical ruler is open.

For comparison, in the [c5 oscillator calculation](../../../../openwave/joint_field/sphere_field.py)
the face frequency is ν = √(k(1−h²k/4)), with h = 1/3 and
h²k = λ. The corresponding link variance is κk/(2ν),
κ = h/(2χ) and χ = 1/108. Multiplying by 4χ gives precisely
g₁. This explains the fit. Changing the stationary mode
occupation from zero to 1−t preserves the mean pulses and
changes the measured ratios to .382784 and .381694.
A uniform occupation only changes a common gain and remains
tied on the ratios.

## Why the higher dimensions miss even with free gain

For d ≥ 1 only even steps return. Assign j positive steps
and j negative steps, then compare their counts by axis.
The return probability is aⱼ bⱼ, where bⱼ is the squared
norm of the distribution of counts for j independent axis
draws. Thus b₀ = 1 and b₁ = 1/d. Each new distribution is
an average of translates of the previous one, so its
squared norm cannot increase.

Write Mⱼ for the u-weighted sum of λ t²ʲ. The predicted
ratio is the average of Mⱼ₊₁/Mⱼ with weights aⱼ bⱼ Mⱼ.
The terms increase weakly by Cauchy–Schwarz. For d ≥ 2
replace b by (1, 1/2, 1/2, …). The old weights divided
by the new are nonincreasing. Reweighting back can only
lower the average, since each pairwise product of differences
of the terms and reweighting factors is nonpositive.
The sums converge by the gap. This proves the upper bound
in the table. The calculation uses (g₁+λ)/2 for that row.
The [Lean comparison](Depth.lean) checks the finite
reweighting inequality after clearing denominators. Each
finite moment here is rational since BBᵀ is rational and
the moment is a matrix polynomial on a unit link. The
same file checks the scalar extension equation and the
unseen square in the propagation test. The mode sums,
gap bounds and choice of comparison class are separate.

Consequently either receiver can select d = 1 within this
class once its ratio intervals separate. With fresh
independent trials the finitely many sample means and
contrasts converge almost surely. The strict gaps exceed
the fixed truncation bounds below, so eventual agreement
of these two choices follows under the given preparation.

## Prediction from just the local return

For cos θ = t the mean of xₙ₋₁ and xₙ supplies cos(nθ)
per axis for n positive. Use x₀ for the constant. Expand
tᵏ as the average of cos(mθ) for m the displacement after
k fair signed steps. The filter forms all powers before
discarding displacements beyond the window. It needs no
other holder's record or eigensystem. A lag ℓ covariance
uses the product with cos(ℓθ), retaining |m| ≤ 768−ℓ.

Take N = 4096 even terms. The omitted screen contribution
after 2N steps is at most 2 exp(−2N/800). For the line,
multiply this by 1/√(πN), since aⱼ decreases and a_N is
the average of cos²ᴺ over [0,π/2], bounded by integrating
exp(−Nx²). The higher bound has half the line tail.
For k ≤ 2N+2 the discarded signed walks have total
probability at most 2 exp(−(768−ℓ)²/(2k)), by the
exponential moment bound cosh(s) ≤ exp(s²/2). Each
line term uses two powers with coefficients at most two.
The total cutoff allowance is therefore

    8N exp(−(768−ℓ)²/(2(2N+2))).

At zero lag the combined bounds are .000072, .00000063
and .00000032, respectively, in 4χ variance units.
These are mathematical truncation estimates. The reported
floating point differences are numerical controls.

The direct [screen iteration](screen.py) carries only the
current face average and updates its weight by
aⱼ₊₁/aⱼ = (2j+1)/(2j+2). It needs no extra coordinates.
A second calculation explicitly advances a normal walk
killed at ±129. The two predictions agree within 10⁻⁹
on these contacts. In two extra directions a diagonal
change of coordinates gives two independent signed walks,
hence return probability aⱼ². The corresponding ratios
are .385970 and .385225.

The memory construction ties the infinite line on all
these boundary statistics. Other normal rules, detector
weights and world descriptions remain possible. A claim
that these observers inhabit a smooth 3+1 geometry needs
further shared ranging, clock and source comparisons.

## Reproduce the comparison

From the repository root, run the following in a POSIX shell.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.depth
for part in readout screen contact propagation trials
do
    python -B -m "$m.$part"
done
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
