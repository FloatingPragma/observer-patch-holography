# What does the distributed phase change cost?

**A distributed reading of the held and shared work
cannot give the single free response in the stationary
one-count chart.** The conclusion uses the entire
accepted band. It allows assignment of a shared record
anywhere on the segment between its reporters.

[Instrument](README.md) · [Rational bounds](limits.py) ·
[Decision](reader.py) · [Scalar checks](EnergyPorts.lean)

## Which observer claim is tested?

Use the charge, price H above base, labels and field of
the [purchase](FIELD.md). Require the
[stationary message comparison](../causal_range/SIGNAL.md)
to register the same endpoints and clock. In light
counts their positions Xᵢ then satisfy |Xᵢ−Xⱼ| ≤ 1
on each active contact. This is a hypothesis about the
two preparations. It need not hold for a collective
controller with a separate communication path.

Give each held work record the position of its charge
reporter. A link can have one position on the segment,
or use separate coherent arms with weights adding to
one at different fractions of the segment. Use the same
weights when reversing. Call a link balanced if its
mean fraction is 1/2. Define d = 1/2 when every link
is balanced and d = 1 otherwise. For any one command
apply a phase exp(±iqX) along one axis of the work
records, q = 1/8. Compare m = 6 commands, or m = 2
for one axis, on independent copies. Return through the
inverse operation and read the energy. Treat tags left
over and switch refusals as failures.

A free branch initially at rest with dispersion
E(q)² = E²+q² should gain √(E²+q²)−E on each success
if this is a momentum command of strength q. The test
includes the hypothesis that the work above base gives
its rest energy. No assertion about a pre-existing
trajectory enters this comparison.

## Normalize the work records

Write J for the work amplitudes, J†J = H, and
V = J H⁻¹ᐟ². The positive lower bound L on H makes
V an isometry. The records have price JJ† and the
incoming charge has price H. This is a specified
detector extension. The nonzero spectra match and
V intertwines them. The work switch supplies total
credit S = 8 above base after the purchase is settled.
Register energy is nonnegative. At a phase command
project to JJ† ≤ S at output and keep the first
failure as in the [positive switch](../interchange/WORK.md).
The return through V† discards the kernel with a
flag. Thus for phase D on the records the recovered
column is the projection to H ≤ S of Aψ, where

    A = V† D V.

A coherent choice of two endpoints produces the
average phase in the recovered amplitude. Reading one
arm before the inverse would change the experiment.

Fix an input bin of width at most b = 10⁻⁷ with
lower edge E and unit input ψ. Clip bins to the
known price band [L,h]. All estimates apply to each
bin and to mixtures. Put φ = √E H⁻¹ᐟ² ψ, so ‖φ‖ ≤ 1
and ‖(H−E)φ‖ ≤ b. Let U put the same phase on the
charge addresses. Write u = Uφ and

    B = J† D J,   z = Bφ − E u.

For y = E u+z completing the square gives

    E ⟨Aψ,(H−E)Aψ⟩ = ⟨y,(1−E/H)y⟩
      = E ⟨u,(H−E)u⟩ + ‖z‖²
        − E ‖H⁻¹ᐟ² ((H−E)u−z)‖².

All phases here act on placement or contact flags and
preserve the domain of the held occupation operator.
The links are bounded. The estimate uses no commutation
of a placement phase with the full price.

## Bound the two positive contributions

Sum over commands. On the first term opposite phases
give the signed-link [impulse formula](../impulse/BOUNDS.md)
with the squared difference replaced by
2(1−cos(q ΔX)) ≤ q² ΔX². For a negative overlap drop
the negative contribution before making this replacement.
Use at most three contacts and the bin width. The sum
is bounded above by 3gh q² + m h b.

Separate z into (B−U H)φ and U(H−E)φ. The site part
cancels from the first vector. At i a link contributes
g times the difference between its mean phase and
the site phase times the transported difference δᵢⱼ of
the inputs at i and j. At the two ends the absolute
phase differences are bounded by q times the absolute
axis step times t and 1−t, where t is the mean fraction
from i. Their squared factors sum to at most d. Apply
Cauchy to at most three incident contributions, sum
over signs and axes, and use

    g Σ_links ‖δᵢⱼ‖² ≤ h−w,    w = .123 ≤ W.

Thus Σ ‖z‖² ≤ (q√(6gd(h−w)) + √m b)². With

    C = 3gh + m h b/q² + (√(6gd(h−w)) + √m b/q)²,

the sum of E times the mean gains divided by q²,
including failures with score zero, is at most C.
Projection away from energies above S only removes
positive gains.

## Keep the missed returns

Before the energy cutoff the probability lost to the
orthogonal flag is at most ‖(D J−J U)φ‖²/E. Indeed
the closest point in the range of V is no farther
than J Uφ/√E from D Vψ. At a fraction s of a link
the squared contribution is at most

    g q² ΔX² (s ‖φᵢ‖² + (1−s) ‖φⱼ‖²)

by convexity. Sum the arms, signs, axes and links.
Total recovery before cutoff is at least
R = m−6gd q²/L. Above any stop c > h the sum of
probabilities is bounded by

    T/(c−L),   T = m(h−L)+C q²/L.

This follows from the same signed estimate by adding
E−L on each recovered outcome. Use c = S for the
normalized reader.

For the three-count pulse, record a forward hit first.
It has probability at least a = sin²(3√L) because
the band is on the increasing part of the transfer.
The normalized hit is Vψ′ for an input ψ′ in the
same bin. The preceding estimates apply to ψ′. After
the phase the reverse pulse multiplies each recovered
probability of price y by sin²(3√y). For negative
gains this factor is at least a. Allow the increase

    C′ = C + m h (h−L)(1−a)/q².

On [L,.4] the factor is at least the smaller of a
and sin²(3√.4), since it has only one maximum there.
Multiply R−T/(.4−L) by that smaller value to bound
recovery given the initial hit. The missed first
transfer is included in the decision below.

## Compare the actual records

Write R₀ for the recovery bound including the energy
cutoff, conditional on forward transfer in the pulse
test. Read the terminal bin's lower edge y. A free
success requires E(y−E)/q² at least

    f = L/(√(L²+q²)+L) − h b/q².

The following numbers are summed over commands before
multiplication by the initial transfer probability.
Upper endpoints round up and lower endpoints round down.

| Instrument | Rate | Axes | Link assignment | Upper C or C′ | Required f R₀ above |
| --- | --- | ---: | --- | ---: | ---: |
| Normalized | π/4 | 1 | Balanced | .738 | .811 |
| Normalized | π/4 | 3 | Any | .962 | 2.529 |
| Normalized | π/8 | 3 | Any | .365 | 2.510 |
| Three counts | π/4 | 1 | Balanced | .801 | .497 |
| Three counts | π/4 | 3 | Any | 1.152 | 1.773 |
| Three counts | π/8 | 3 | Any | .673 | 1.826 |

The full-rate one-axis pulse bound is inconclusive.
For three axes choose a command uniformly. Score
min(.5,E(y−E)/q²)−f on success and zero on any failure.
The command sum and initial transfer bound give mean
below −.096 for either instrument at either rate.
Under the successful free-line prediction each score
is nonnegative. Clipping also excludes detection of
a rare large energy tail as a free-line hit. This
finite test requires the stated line prediction,
not merely a condition on an unclipped average.

The range is below .94. In 1024 independent purchases
that passed the initial credit check, a mean at least
−.048 rejects the small-response prediction at one-sided
risk below .005 by Hoeffding. A smaller mean contradicts
the exact successful free-line prediction. Retain all
purchase refusals in a separate log. The count assumes
ideal control of pulses, phases and work bins.

An alternative report uses the untruncated mean gain
on recovered events. For positive gain δ the inferred
free price would be (q²/δ−δ)/2. Since
δ ≤ q² C′/(L R₀)+b on the pulse reader, any such
three-axis price exceeds .304 at π/4, above the .218
credit. This is a discrepancy between two measurements
under the stated interpretation. It is not a measured
electron mass.
