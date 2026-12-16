# Dating a material comparison across BC

**2a · A timing prediction.** On the eleven-home G launch, three ordered
colour comparisons distinguish 36 possible pairs of appointments even
with an unknown complex gain at each appointment. **2b · Clock limit.**
On these same copies no fixed real weighting of the homes gives the
unsmeared inverse-square correlation of a point clock, even allowing a
change of time coordinate and local gains.

[Predicted signs and held counts](guide_clock.json) ·
[Calculation](guide_clock.py) · [Interval checks](test_guide_clock.py)

## Which records?

Use the [one-positive G trial](../row_04/rail_tag.md), including its
Level 202 r3000 registration, exterior +1 third at G, zero initial
tree flux, parked faces and repeated five-write schedule. From the
matched launch each participating holder counts continuing writes
including waits. A sweep is five such writes. Prepare (1+2)/√2 at G,
vacancies elsewhere. This is the prepared material release, distinct
from the populated eleven-home inventory.

Let F equal −1 on CDEHLF and +1 on GABJK. The occupation of the first
set can change only across BC, so the change of (1−F)/2 measures the
net charge transfer in units of a third. On fresh copies at sweep i
reverse the phase of colour 2 on the negative side. At j>i each home
reads X or Y of the two colours, with Y|1⟩=i|2⟩. Count vacancies as
zero, multiply by the local F and sum. Keep every attempt. No position
measurement intervenes. The trigger, matched copies, colour phase
standard and challenge are supplied. These are simulated follow-ups.

For the native sweep U and placement ψᵢ=Uⁱ|G⟩ the two answers combine as

    Kij = mean X + i mean Y = ⟨F ψⱼ, U^(j−i) F ψᵢ⟩.

Indeed the two terminal colour amplitudes are ψⱼ and U^(j−i) F ψᵢ,
each divided by √2. The endpoint sign is classical. This compares a
cut occupation coherently. It does not observe a sharp crossing time.
Replacing F by any fixed real profile f works by rescaling to |f|≤1,
randomizing the first sign to that local mean and weighting the final
reports. Restore the known squared scale.

## Withhold the appointments

Allow Kij to be multiplied by conj(cᵢ)cⱼ for arbitrary nonzero complex
gains stable across copies. The phase of K0i Kij conj(K0j) is invariant.
Three comparisons form the shortest loop using only off-diagonal pairs.
On a forest the endpoint gains can reproduce any nonzero edge values
by successive division. Pair-dependent gain changes or unknown additive
backgrounds would invalidate this calibration.

Decode by the nearest phase on the unit circle in the exact v4 table.
Each nonzero complex answer with relative error ε changes its argument
by at most asin ε. Thus a separation greater than 6 asin ε in chord
distance suffices. The tests independently enclose the gates and gaps.

| Allowed sweep labels | Pairs | Smallest chord exceeds | Sufficient ε |
|---|---:|---:|---:|
| 1 ≤ i < j = 9 | 8 | .00629 | .001 |
| 2 ≤ i < j ≤ 10 | 36 | .000110 | .000017 |

The first sweep cannot cross BC from G. With i=1 the triangle phase
is zero for every j here. The timing result relies on coherent motion,
the known repeated schedule and the stated finite label sets.

**Held position check.** For the simulated challenge at (3,9), withhold
the two labels and apply independent endpoint gains. The decoded first
appointment predicts J probability .255246943 on copies stopped there
without earlier marks. The existing [trial extract](../row_04/rail_tag.json)
for this same 12+ input gave 1,070,899 of 4,194,304, within its simultaneous
.00117 allowance. Marking positions at sweeps one and two instead gave
655,564, agreeing with .156250. The two field labels P and Q in that
extract decode the same sampled terminal placement. These counts check
the consequence at one date. The phase precision above is a requirement,
not a measured accuracy of the earlier trial.

## Could the same answers be a point-clock current?

Test the additional hypothesis Kij = −conj(cᵢ)cⱼ/(uⱼ−uᵢ)² for distinct
increasing real dates. This allows arbitrary clock spacing. Expanding
the four differences requires

    √|K03 K69/(K06 K39)| = 1 + √|K03 K69/(K09 K36)|.

For the BC mask the sides are **1.624874 and 4.137860**. Even 40%
relative changes per answer cannot close the gap. Divide through by
the common numerator. Equality requires

    1/√|K06 K39| = 1/√|K03 K69| + 1/√|K09 K36|.

The three terms change by factors between 1/1.4 and 1/0.6, and
1.4 × 1.624874 < 0.6 × 4.137860.

**All fixed real profiles, including nonnegative mixtures.** In the
unscaled answers K0i = f_G Σ f_h |ψᵢ(h)|² is real. Every point-clock
triangle must be negative real. A zero answer already fails. Otherwise
all Kij must therefore be real before gains. Adding a real constant
to f changes only real terms, by unitarity. Write h for f−f_G on the
other ten homes. For the fifteen lexicographically ordered pairs of
(3,4,5,6,7,9), use the integer vector

    w = (−12,−28,16,2,−51,−38,−15,13,32,−52,14,−11,−68,−28,37).

Then Σ wᵢⱼ Im Kij ≥ .017 ‖h‖². The test builds each five-layer gate
from the exchange and electric depth using interval arithmetic and
checks all leading principal minors of the resulting real quadratic
form minus .017 I. Thus zero imaginary parts force constant masks,
even if fixed nonnegative mixtures are taken before common gains.
Constant masks give positive triangles or zero.

For a resolution bound let H and a be the correspondingly weighted
means of ‖h‖² and f_G². When H ≤ a/9, Re Kij ≥ a−2√(aH)−H ≥ 2a/9
and the launch factors are positive unless the entire signal vanishes.
Otherwise |Kij| ≤ (√a+√H)² ≤ 16H and some |Im Kij| ≥ .017 H/417.
Its triangle lies at least asin(.017/(417·16)) from the real axis.
Even 8 × 10⁻⁷ relative changes per nonzero complex entry cannot make
the exact table a point clock, since three angle errors sum to less.

This finite exclusion uses the launch as one of the comparisons.
It leaves open other source preparations, changing masks, smeared
comparisons and the [paired current on other guides](../row_28/guide_current.md).
The inferred durations are material counts. A light signal or an
independent clock calibration at those appointments is still required
to infer a common physical range.

Reproduce with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.guide_clock`.
