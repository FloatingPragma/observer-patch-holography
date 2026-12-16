# How do the observers measure the signed price?

[Observers and results](README.md) · [Count inversion](balance.py) ·
[Electric costs](TREE.md) · [Independent matrices](test_fixed_fork.py)

## 2a · What does one transfer cost?

Use either constant mode of the [paired transport](PACKET.md).
Its singular value is zero. Start with A and reference B
occupied. For addition open the comparison between B
and reference B. For withdrawal compare A with reference A.
Use separate copies. Each comparison contributes γ(I−S)
for the corresponding whole exchange. Hold every interaction
fixed from release to the stop. In the two reachable
placements, before and after transfer, the generator
apart from a constant is

    H = [ −d   −γ ]      2d = Δ, the cost relative to the store.
        [ −γ    d ]

Choose the weakest positive relay rate for γ. Calibrate
by transferring neutral upper 4 against a vacancy with
the same exposure. The unchanged electric reading then
gives probability sin²(8γ). Invert on 0 < 8γ < π/2.
The two homes measure .0490865 to .0490883 together
as an enclosing range. This assumes the same exposure
for the charged comparison. The raw v4 rate alone
would require a different service interval.

### Which seat question supplies the sign?

Adapt the [charged continuation method](../../../../../../openwave/row_23/seat_sign.md)
to this two-position release. That experiment uses
different holders and bookings. Here measure the transfer
rate p at eight counts. On three fresh copies of the
preparation use eight counts, apply phase 1, i or −i at
the receiving seat and continue another eight counts
with the same generator. Measure the final transfer
rates q, q₊, q₋ respectively. These are unconditional.
No first measurement interrupts a continuing copy.

With ω = √(γ²+d²), write c = cos(8ω), x = γ sin(8ω)/ω
and y = d sin(8ω)/ω. The two diagonal entries of the
propagator are c±iy with plus at the start. Both off-diagonal
entries are ix. Thus

    p = x²,   q = 4 x² c²,   q± = 2 x² (c±y)².

The first lobe has x,c positive. The single tests use
|Δ| ≤ 18/108 from the one-link changes and the stated
control shifts. This places 8ω below π/2 at the measured
upper rate. The exchange mean at eight is

    X = 2xy = (q₊−q₋)/(2√q).

The first transfer and the uninterrupted second reading
are both invariant under Δ → −Δ. The two phase readings
interchange. The sign of the calibrated phase actuator
is essential. At the optical home the four frequencies
for addition are .145838, .491469, .306995 and .191283.

The occupation change costs pΔ. The exchange contribution
changes by −γX. Fixed-generator conservation now gives

    Δ = γ (q₊−q₋)/(2p√q).

Use interval endpoints of all five measured rates,
including the blank. Reject zero lower bounds on p or q.
No terminal price enters this inverse. At unit transfer
an added lower contributes −3 in charge thirds on the
receiving cut, while a withdrawal contributes +3. The
reference cut gives the opposite change.

The two intermediate phase operations do work. Compare
the expectation of H immediately before and after that
phase. The two changes on the nominal single trial are
+.038464 and −.030362 in phase units. The replay verifies
each against the final energy change. They belong to
separate sign measurements. They supply no energy to
the uninterrupted pair release.

## Which source can pay for two transfers?

Set the first reference field f from −3 to zero and
the second to −3−f. Each reference change now releases
e = −b(f), with b the signed [electric bill](TREE.md).
Open both comparisons simultaneously. Within the four
reachable states label the first bit by withdrawal
and the second by addition. A comparison flips its own
bit and leaves the other fixed. This follows by the
explicit stock and field updates on all six words.

At J = G the two costs add. For each single measurement
use d = (Δ−e)/2 in the corresponding two-state generator.
The two operators act on distinct bits and commute.
At stop t each transfers with probability

    P = (γ sin(tω)/ω)².

The four frequencies are the product of those two binary
laws. The plus port for each exchange has probability
1/2 + dP/γ. On separate copies after each stop apply
phase i on that bit's destination, then mix by (I+iS)/√2.
Reading its destination gives the plus port, including
when the other bit is unresolved. The [paid visit](../paid_path/PATH.md)
implements that mixer up to common phase in its own
analysis register. Coherent transfer to that analyser
and its calibration are supplied. The replay checks
the result against the direct exchange expectation.

At f = −2 the detunings vanish and γ = π/64. At
16 counts each joint outcome has probability 1/4.
At 32 the receiver has promoted its lower from A to B
with certainty. The reference has made the opposite
change. At 64 the input returns up to a common phase.
These are three separate stops on independent copies.
Keeping a sharp record at 16 in the returning trial
would change its evolution.

### What would give the wrong answer?

At f = −3 and −1 the transfer fractions tie. The
exchange means at 32 have opposite signs near −.81114
and +.81114. At f = 0 the probability of completing
both transfers is about .045005. The two-source test
therefore checks signs and misses as well as resonance.

Shortening the trunk while retaining G changes each
single cost by −9/108. A completed neutral promotion
still has the original energy. The intermediate
one-charge alternatives now have a different price.
Even using that control's own single readings, the
independent prediction fails at all three stops for
f = −2. The measured double transfer is about .64898
at 32. The largest error there exceeds .44. As a second
control give each lower on the receiving side a common
extra price 1/108. The two measured costs separate
near .01852 and .03704 while their sum stays unchanged.
A uniform price on both sides remains invisible at
conserved total inventory.

## Mean work from the observer records

Use the four outcome frequencies and the two plus-port
frequencies, each on its stated copies. Multiply the
observed occupation changes by the measured squared
field differences on the terminal, reference and trunk.
An exactly single transfer leaves zero or two occupied
terminal seats. Its trunk increment is J. The holding
term then drops by G. At zero singular value the holding
operator is diagonal, so both mean changes use the same
two frequencies. For each comparison use γ(1−2P₊).
No detector assigns a sharp exchange sign and a sharp
occupation to the same copy.

At resonance after 16 counts the trunk gains about .625
and the holding term loses .625. The terminal gain and
reference loss are each about .02778 in magnitude.
At 32 the trunk and holding terms return to their initial
values. The source and receiver exchange 6/108. Over all
nominal stops the largest absolute measured residual is
below 4.4 × 10⁻⁷ with a propagated radius below .0000255.
This measures mean balance with known electric and holding
normalizations. The two cancelling holding and trunk
terms share data. Their cancellation at J = G follows
from the chosen coefficients.

If the comparison interactions are turned on at release
and off at the stop, their mean opening cost is γ per
comparison. Closing returns γ(1−X). The net draw γX
vanishes on resonance. Off resonance it pays the
mismatch. The comparison terms in the ledger already
include this exchange with opposite sign. Do not book
it twice. The construction assumes the prepared supply,
calibrated analysis pulses and a source of phase control.
The cost of constructing those devices is outside the
release balance.

## Uncertainty

Use 2³⁸ simulated trials per setting. The two-sided
Hoeffding radius at risk .0001 is below .000004245.
Add 10⁻¹⁰ for numerical comparisons. For a held joint
rate let r and s denote the half widths in γ and the
single price. The operator norm of the change in each
centred generator is at most √(r²+s²/4). Integrating
the change of the unitary bounds each event error by
t times the sum over both generators. Add the count
radius. At both homes all 72 nominal comparisons per
home agree within .000242. The maximum absolute error
is below .0000081. For the work ledger sum absolute
coefficient times count radius, including the blank
rate error in each comparison.

Per home the three training runs each take nine rates.
The four sources and shortened control each use six
rates at three stops. The [packet and its control](PACKET.md)
add eight rates. The union bound for both homes is
.025. It covers the ideal count experiments. Numerical
approximations and fabrication errors require separate
allowances.
