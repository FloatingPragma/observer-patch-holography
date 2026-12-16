# Can charge motion distinguish two plane orders?

**2a · Reversing the planes changes the signed occupation
from about +.0292 to −.0292 on both banks.** No spin
rotation is applied. A model in which the three odd pulse
operators lie in one two-dimensional linear span fails.
The [planar implementation with internal pairs](../README.md#how-much-information-must-a-plane-carry)
can still reproduce the result.

[Design](PLAN.md) · [Arms](source.py) · [Occupation reader](read.py) ·
[Two copies](pair.py) · [Tests](test_turns.py) · [Scalar identities in Lean](Order.lean)

## Which excitation is tested?

Use the depth-eight [paid array](../README.md). L adds one
lower on its sheet. On independent preparations R removes
one from its sheet. Use zero surface pitch and zero twist.
Take the [absolute debit gate](../store.py) between zero
and one radian per T = 256 local counts. Both banks pass
about one trial in 124. Include refusals in the record.
Only the zero normal pitch and its lowest doublet pass
on this array. Opposite spins have the same switch work.
The gate and the arm superposition are supplied.

Use equal copies of the filled reference in every arm.
Coherently distribute one injection mode across them with
specified path signs. The injection switch and store are
common. Use a uniform mixture of the two source spins.
Ask for the occupation n of a uniform output arm sum,
with the original sheet profile and a fresh random spin.
No polarizing measurement or spin alignment of the two
receivers enters the fit.

## What is a plane experiment?

On every oriented hop along i add phase ±q, q = π/(4T).
A two-step hop gets twice the phase. Hold for tT continuing
counts and restore the links. The array is translation
invariant, so the accepted orbital evolves by the finite
block at ±q along i. Every filled orbital undergoes the
same prescribed field history at its own pitch.

Write Uᵢ± for these two propagators and Oᵢ = (Uᵢ+−Uᵢ−)/2.
Compare the two pulse orders on each pair of axes by

    Cᵢⱼ = (OⱼOᵢ−OᵢOⱼ)/2.

This is a signed sum of eight unitary paths with equal
magnitudes. Two successive planes use 64 paths. The two
collections A and B have equal size. Randomly multiply
the input signs of B by r = ±1. The terminal statistic
on admitted trials is s r(2n−1), where s = +1 for L and
−1 for R. The filled backgrounds can respond to the pulses,
yet each diagonal background is independent of r. Its
contribution cancels. Adding one orbital changes its
projector with sign +1, removing one with sign −1.

Let P and W have as columns the two normalized admitted
spinors and the two sheet taps in the internal block.
The expected score is

    Re Tr[(W†AP)† W†BP] / (4D).

The uniform output gives (A+rB)/2, the sheet overlap
gives 1/√D, and the two independent spin choices give
the factor 1/4 in the squared norm. Divide each measured
score by a fresh idle score. The [path check](test_turns.py)
sums all 128 paths with direct exponentials. It checks the
filled zero-pitch reference and the comparator with both
signs. Spectator pitches cancel by the same sign average.

### A finite exclusion

If all Oᵢ are combinations aᵢU+bᵢV for two fixed operators
on the admitted motion space and its intermediate states,
each Cᵢⱼ is a scalar times the same commutator. The two
plane products then coincide. Taking A = C_yz C_xy and
B = C_xy C_yz would give a nonnegative score, identical
to A against A. The measured negative sign excludes this
linear hypothesis. A surface with three independent
internal responses is outside the exclusion.

### Why does this array give a minus sign?

In the [reversal basis](../README.md#which-charge-travels-on-that-geometry)
write Hᵢ± = M τ_z ± y τ_x σᵢ in units per T. Here y =
Tv sin q and M is the internal link at the given pitch.
The same M applies on each axis. With E² = M²+y² the
odd pulse is −i y sin(tE) τ_x σᵢ/E. Thus

    C_xy = i F σ_z,       C_yz = i F σ_x,
    F = y² sin²(tE)/E².

The two products have opposite signs on the full internal
space. This conclusion uses the Pauli kinetic blocks of
the comparison law. It tests their link response with
unpolarized charges. It does not derive a spatial spin
representation from the v4 tree.

## Weighing before comparing the orders

On the isolated branch use E² = m²+y² at zero internal
link correction. Comparing one plane against itself gives
R(t) = (y sin(tE)/E)⁴ after idle normalization. Require
0 < E < π/4. The two measurements at t = 2 and 4 give

    cos(2E) = (R(4)/R(2))^(1/4)/2,
    y = R(2)^(1/4) E/sin(2E),     m = √(E²−y²).

Use the increasing ratio E/sin(2E), then the decreasing
sin(3E)/E for the reserved hold. The scalar branch is
checked by the [full-stock price and speed](../winding/README.md)
and the independent normal motion test.

| Simulated estimate or reserved measurement | L | R |
| --- | ---: | ---: |
| m, radians per T | .29412 to .29502 | .29408 to .29497 |
| v, spatial steps per count | .35339 to .35375 | .35334 to .35370 |
| xy at 3T | .17069 to .17090 | .17069 to .17089 |
| yz at 3T | .17070 to .17091 | .17071 to .17091 |
| Both planes in the same order | .02908 to .02926 | .02908 to .02926 |
| Reversed order in the second collection | −.02927 to −.02909 | −.02924 to −.02906 |

All eight held comparisons fit R(3), R(3)² and −R(3)² as
appropriate. Slowing only z by a tenth leaves the xy fit
and fails the three reserved comparisons involving z on
each bank. The negative sign survives. Reversing the z
coupling passes them all. The [directional current](../current/README.md)
resolves that ambiguity. Replacing σ·sin k with |sin k| I
preserves the full free spectrum and gives zero odd motion
at the selected pitch. This scalar control is nonlocal.

### What do the pulses cost?

For each sequence take the average of UρU† over physical
paths with their positive weights, before terminal selection.
The added orbital or vacancy changes the input relative to
the filled reference by sρ, with ρ = PP†/2. Every field
switch contributes the expectation of the new generator
less the old one. Between switches each fixed generator
conserves its own expectation. Since the final links are
restored, the sum relative to a matched driven blank is

    s Tr[H₀ (mean(UρU†)−ρ)].

The fee cancels. At 3T the difference for one plane is
−.285687 and for both planes −.294283 radians per T.
The occupied reference itself can absorb work. These are
calculated differences per admitted trial. Absolute field
preparation, resetting the apparatus and generating the
coherent arms remain separate.

## Is the charge and exchange reading on the same trials?

Repeat the reversed order test on two identical banks.
Use the same path sign in both. Each independently passes
the work gate. Choose a common random spin label, or two
opposite labels. Apply a balanced mixer between every
pair of corresponding output modes. It commutes with the
identical path drives. The filled parts are unchanged by
this mixer. Measure by how much the total stock of each
output bank differs from its reference.

For two extra orbitals or two vacancies with overlap c
the sum of squared one-per-bank minors is (1+|c|²)/2.
On the split branch the one-bank input averaged over the
common random label is again unpolarized. The opposite-label
case gives the same marginal by tracing out the other
output. Read the reversed order tap and a phase of a
compensating electric cut on these very trials. The cut
depends only on total stock. For f = ±1 its sine has
angle ((f+δ)²−f²)/108, using the [v4 electric price](../../../../../SPEC.md).
Use the short branch for |δ| ≤ 3 in thirds. The difference
of the two angles multiplied by 27 gives δ.

* Both banks give a split probability above .999998
  with equal labels and within .000003 of half with
  opposite labels. Keeping a distinct source mark makes
  both cases consistent with half.
* L resolves −3 thirds and R +3 thirds to within .0004.
  Each of the eight split samples retains a negative
  tap consistent with the separate order experiment.

Antisymmetric occupation and the compensating cut coupling
are construction inputs. These tests link their readings
to the motion and work measurements. The [physical mass
exclusion](../../../SCALE.md) still applies.

## Resolution and replay

Use 2⁵⁵ synthetic binomial attempts per tap. For N admitted
trials give a signed mean width √(2 log(2·65536/.01)/N)
plus 10⁻¹². Use the same rule conditional on splitting.
For a ratio a/b widen by (ε_a+|a/b|ε_b)/(b−ε_b).
Require the idle score above 1/(4·116), which puts the
squared internal overlap above 1/2 for all allowed periods.
The link perturbation is at most Tπ q⁴/128 < 6 × 10⁻¹⁰.
A product of at most four pulses held at most 4T changes
in norm by at most 16 times this bound by unitary
integration. The signed averages are contractions. With
the idle lower bound, a further 2 × 10⁻⁷ in each ratio
covers this error. The comparisons use joint 99% margins.
The [winding experiment](../winding/BOUNDS.md) has its own
budget. The precision refers to simulated trials.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.turns
python -B -m "$p" --raw
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
