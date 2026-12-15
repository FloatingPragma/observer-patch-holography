# How much price could the clock miss?

**At 99% simultaneous confidence, missed oscillator turns
can raise either mobile contact's lowest price by at most
.000002785 radians per matched count in the simulated
test.** The allowed change on either six-placement cycle
is at most .00000557 in either label sector. These bounds
allow arbitrarily many extra full turns on any subset of
the measured modes.

[Design](BRANCH_PLAN.md) · [Trial code](extra_turns.py) ·
[Tests](test_port_work.py) · [Scalar checks](Interchange.lean)

## Which ambiguity?

Use the [four observers and twelve directed preparations](PORT_WORK.md)
on the [same Level 4 registration and matched counts](README.md).
Keep the static prices, calibrated real displacements,
zero of the blank, held controls, switching apparatus and
exchange rate g = π/4. The moving modes have principal
frequencies θ in (0, 1.24). Allow a fixed nonnegative
integer k per mode and take its frequency to be θ+2πk,
with the same number operator in the displaced basis.
During each free count with endpoints held, every number
line picks up exactly the original phase. Thus all the
delayed electric readings in the [work forecast](PORT_WORK.md)
tie. The simultaneous mobile motion can still change.

## Test the sharp launch with six units

Launch a single pair from blank on each directed spoke.
Use the [collective register](../joint_price/SUPPLY.md)
at six units of credit with the endpoints held. The
calculation uses the ideal fixed-total-energy comparison.
The continuing flag records success whenever the selected
line can be funded. Retain all refusals. The energy
comparisons are in radians per matched count, with
fresh stores and preparations. The switch is supplied
and its controller reset cost is outside this comparison.

A sharp displacement on the vacuum gives independent
Poisson occupations with means |αₘ|² for the calibrated
[displacements](../joint_price/SPECTRUM.md). Its price is
the nonnegative static price V plus the sum of frequencies
times occupations. The register measures the spectral
weight above six as the refusal probability. This remains
true for a degenerate price since the test sums weights.
For the principal generator Markov's inequality applied
to the exponential of six times the price gives

    P(refuse) ≤ exp(6(V−6) + Σₘ |αₘ|² (exp(6θₘ)−1)).

The largest computed upper bound is below 7 × 10⁻¹³.
For k = 1 on every mode any quantum is too expensive.
The exact refusal probability becomes 1−exp(−Σₘ |αₘ|²),
between .0307 and .0424.

On each of the twelve settings sample a million independent
launches. Draw the Poisson total, then draw the mode of
each quantum in proportion to its mean. Apply the two
credit tests to the same occupations. With seed 11971207
the principal model gave zero refusals at every setting.
The changed generator gave 30,691 to 42,076 per setting.
These are synthetic records. Their source is the stated
oscillator and register model, with the archived chart
supplying the connections.

At any setting with zero refusals the simultaneous upper
limit on the refusal probability is

    r = 1 − (.01/12)^(1/1000000) < .000007091.

Indeed, a setting with probability above r gives this
outcome with probability less than .01/12. Sum the
error probabilities over settings. This argument uses
independence of fresh attempts within each setting.
It does not use a bound on the size of an unpaid bill.

## From refusals to the lowest price

Let B be the unknown set of modes with k positive. Any
occupation in B costs more than the credit. Therefore
a successful spoke launch requires the vacuum in B.
For each spoke e, the absolute overlap of the two
displaced vacua on B obeys

    sₑ = exp(−Σₘ∈B |αₘₑ|²/2) ≥ √(1−r).

The same displacement occurs whenever a charge crosses
that spoke. Reversal and a common change of field origin
do not change its length. The shifts are real, so adjacent
vacua have the indicated positive overlap.

Write E for the principal lowest energy, E′ for the
alternative, and F for the lowest energy after omitting
the oscillators in B while retaining **all** static
prices and the original hopping terms. In the translated
[contact](../joint_price/SPECTRUM.md) or [cycle](PROOF.md)
basis those terms act as identity on the common oscillator
coordinates, up to the stated label action. Each omitted
displaced number operator is positive. Restoring it and
then increasing its frequency gives F ≤ E ≤ E′.

Take a minimizing vector for F and at each placement
tensor its component with that placement's displaced
vacuum on B. Norm and diagonal cost are unchanged.
All restored number terms now vanish even at very high
frequencies. Only hopping across a spoke changes, by
multiplication by sₑ. For an edge joining components of
norms x and y the price increase is at most

    2g(1−sₑ)xy ≤ g(1−√(1−r))(x²+y²).

This also covers a negative closing link or a unitary
label transport by Cauchy–Schwarz. Sum over the edges.
Each squared norm occurs once on a single contact and
twice on the six-cycle. The [scalar checks](Interchange.lean)
include the edge inequality after clearing denominators
and the cycle sum. The trial principle proves

    0 ≤ E′−E ≤ E′−F ≤ degree × g(1−√(1−r)).

The held ground has all oscillators in their displaced
vacuum, so the bound applies unchanged to the activation
increment. For a difference of two sectors on the same
cycle each shift lies in the same one-sided interval.
Its width also bounds the change in their difference.
The [dense check](test_port_work.py) retains two truncated
oscillators and adds one and 137 turns to one of them
for each cycle sign and for a single contact. The bound
itself uses no occupation cutoff.

The comparison allows only the specified frequency
ambiguity. A different vacuum or a different displacement
on mobile transfers would break the link to the launch.
A clock change could change the principal frequencies.
A constant charge price would change the debit from blank
while cancelling in the activation increment. Opposite
offsets would cancel on every neutral preparation.
The result protects a measured activation
increment within this class. It leaves the free energy
of one identified electron undetermined.
