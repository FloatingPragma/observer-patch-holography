# Can the background accept a resting charge?

## The active price

Each bank has twelve bearings on each of two seats. Use the
[occupied generator](../port_crossings/occupied.py) with
receiving settings (−2,1,3) and (−1,0,2). The balanced tip
increment is δ = 9/108 at either outer A and −δ at the
middle B. Write M for one outer 24-seat matrix and change
the basis sign on the middle tips. The three diagonal
blocks become M, −M, M. The consecutive bridges are gI,
−gI with g = π/4.

Let J send each outer column equally to the two ends with
zero in the middle. Then HJ = JM. The opposed combination
of the ends and the middle instead has matrix

    [[ M, kI], [kI, −M]],     k = √2 g.

On each line r of M the two opposed energies are
±√(r²+k²). All lines of M are positive by the
[port calculation](../port_motion/ORDER.md) and its
[two-seat block](../port_motion/BANK.md). The lowest m
satisfies 0 < m < g. Thus the active guide has 24 negative
lines and the smallest positive line is m with multiplicity
two. The [tree identity](../port_crossings/TREE.md) makes
the energies at fixed filling sums over distinct occupied
modes. Filling the negative lines and adding one more stock
therefore costs m. The floor difference includes the physical
field increments in the declared energy convention and removes
the same parked scalars at both fillings.

## Preparing the reference

Start with all 24 middle seats full and both ends empty.
At exposure j out of L set the bridge multiplier to the
regularized beta integral I(j/L,9,5), as in the
[open guide](../open_guide/lane.py). Apply the fixed generator
for one local count. At each change charge the expectation
of the difference of the two generators on all occupied
columns. The [replay](bank.py) recovers about 14.101275
phase units at L = 1024. The sum of the signed changes agrees
with the change of mean energy to within 10⁻⁹.

The columns have zero projection into J throughout, by the
same block decomposition at every multiplier. The independent
final check projects the occupied columns onto the positive
space. Call the Frobenius norm η. The mean number of unwanted
occupations is η², so the probability of any is at most η².
The full determinant has trace distance at most η from the
stationary filling, uniformly under further fixed exposures.
Computed η is below 10⁻⁹ at 1024 and above .01 at 128 on
both sides. These are numerical checks. The exact admission
uses the empty J space and works even during a poorly
settled reference.

## A two-count transfer

Use the [finite selection](../port_motion/HANDOVER.md) and
the [aligned exchange](../port_crossings/METER.md) at the
donor. The replay carries the two filter success probability,
all single-filter refusals, the meter work and the difference
probability. Keep unseen partners by purifying the received
marginal. Separate copies with the same donor absent give
the blank. Keep the donor contact M active during transfer.

Connect the two banks through a split like the
[delivery experiment](../port_motion/HANDOVER.md). Each feed
carries zero or one extra stock relative to 24 and uses the
length-one rail. Order the donor seats before the receiving
seats. Use the same [tree amplitudes](../port_crossings/TREE.md)
for the enlarged list. Couple corresponding donor seats to
each outer seat with gain g/√2 and equal phase. In the one-stock
description this adds W = g(JD† + DJ†) with D the donor
inclusion into the joined seats. Each hopping term uses the
difference of opposite phase choices, so no extra diagonal
price enters. The feed and tip writes follow each completed
move. A matching of port phases is supplied.

W commutes with the uncoupled generator. A donor column v
therefore enters the guide as −i J exp(−2iM)v in two counts
since 2g = π/2. Every reference column evolves freely. The
incoming mean of W is zero, so both boundary switches cost
zero in expectation. The [test](test_bank.py) checks all
24 inputs and the complete complementary operator. On the
accepted input the extra guide work is .157667218 to the
shown precision. The finite preparation admits a small
unwanted component. The [single-line bound](../port_motion/HANDOVER.md)
and [conditioning argument](../port_crossings/METER.md)
give unwanted probability below 7 × 10⁻¹². This contribution
to the mean is below 2 × 10⁻¹¹ since all outer energies are
below two.

A one-sided feed leaves .03222 of the added weight at the
donor on the high-drop comparison. Reversing the relative
phase leaves .12995 to rounding and the blank alone costs
6.1911 to disconnect. The ledger records the signed changes
of the blank and the addition separately. Preparation and
switch costs cannot all be charged to the admitted stock.
The ledger excludes fabricating the apparatus and resetting
its classical output records.
