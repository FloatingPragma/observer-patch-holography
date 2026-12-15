# What arrives after a recorded launch?

**Both stores report the transfer on more than .99994 of
all attempts.** At each of the [planned settings](HANDOFF.md)
the upper bound for the perpendicular line and the blank
is .000006. The cost conditional on launch lies between
.39260 and .39278 radians per count. It agrees with the
lowest price from the [local clock](CLOCK.md).

This uses another instrument on the same guide. Each contact
lasts 8,192 matched continuing records. Only the coupling
to the guide is local. The tag, compensation, clock matching,
stationary ports and occupied preparation are supplied. The
protocol compares a released charge with a remote recovery.
It measures neither a transit time nor a persistent localized
object.

## What each holder does

L operates at (0,0,0) and R at (1,2,3). Each uses one
stationary store difference d, one four-seat port v at the
chosen address and its own [three-site tag](../turning_scale/BATTERY.md).
On addition the high mode of the tag is paired with an
occupied d and the low mode with an empty d. On removal
reverse the pairing. Thus the two values of the store bit
label orthogonal joint modes. Every hop that changes this
bit changes the tag with it. The joint encoding is an
assumption about the connector. It gives the same graded
matrix elements as a single active bit, including both
blocked occupations. It makes no copy of a superposition.

L starts high and R low. The free tag prices are h and
zero. Write s = +1 on addition and −1 on removal. Relative
to the common 7h per stock the free generator on guide and
active store is F ⊕ sh, up to a constant on removal.
The other store remains isolated. The [compensated electric
rails](../two_lane/supply.py) follow the occupied branches.
The two store bits together start with one lower and the
guide has at most 128. The previous capacity of 129 suffices.

During connection add the hopping term

    −ε X,   X = |v⟩⟨d| + |d⟩⟨v|,   ε = g/512,   g = 2h.

This is the positive difference contact with the same
idle cost ε on every other port. The common term ε per
stock cancels between switching on and off at fixed total
stock. Keep the free dynamics on. In [the implementation](handoff.py)
the Fourier columns only represent the single local v.
No other address couples to d. In particular no uniform
wave is selected by the contact.

The resonant zero-pitch component has amplitude 1/8 at
each address. In the isolated two-mode approximation its
first exchange takes π/(2ε/8) = 8,192 counts. This estimate
motivates the exposure. Every other mode remains in the
calculation. Leaving the idle ports uncompensated gives
about .000507 launch probability on the first input.
Taking the upper rather than lower adjacent tag spacing
gives about .000043.

L disconnects and records whether its tag dropped. R uses
the same control whatever L records, after the agreed one,
seven or 26 continuing records. R then reads whether its
own tag rose. Compare the release label and both bits.
There is no selection of successful runs before reading R.

## Why the first measurement matters

A Slater input with the auxiliary paths retained gives a
gauge-invariant Gaussian density on the active ports. After
the L pulse let A be its guide block, n its store occupation
and x the guide-to-store column. Write p for the chance of
L reporting success. On success and failure respectively
the conditional guide densities are

    A + s xx†/p,      A − s xx†/(1−p).

For example, conditioning on an occupied store subtracts
xx†/n by the two-occupation determinant. The empty-store
formula follows by averaging. These expressions concern
branches of nonzero probability.

Propagate the R store mode back to L's disconnection.
Let y be its guide part. If r is R's unconditional success
probability, joint success has probability

    pr + |y†x|².

The plus sign follows because the required store occupations
are opposite. The other three cells use the two marginals
and normalization. The [independent calculation](test_handoff.py)
builds the generator in position space, projects both
outcomes of the first measurement and evolves them separately.
The displayed formula needs no coherence between the two
values of L's recorded bit. A recording in another basis can
change the answer.

At seven counts choose (v₀ + i v₁)/√2 on each side.
Both banks give joint frequencies within .99995 to .99997.
An equally weighted mixture of the two launch settings
gives .49997 to .49999. This control copies a classical
line choice on the input. It has no effect on which
setting R uses. The comparison tests preparation coherence.
It supplies no trajectory of an identifiable individual.

## What do the meters charge?

On separate copies the [meters](stores.py) measure the
two edge differences on each tag before and after the
contact. Their sum times the independently calibrated g
gives the tag price. To measure X compare the two occupation
rates of (v ± d)/√2 in the joint encoding. The net work of
the switch is ε times the final minus initial expectation
of X. The free price of the guide therefore changes by

    mean tag drop + net switch work.

This identity follows by conservation during the constant
pulse. Projection on the disconnected store bit commutes
with the free price. The matched field contributes no net
change. Summing both holders leaves a residual between
−.000014 and .000049 per attempt. Both switches cost
positive work. The intervals in millionths are 2.50 to
2.58 for L and 2.23 to 2.67 for R. The accounting stops
before erasure of records or manufacture of the controllers.

The mean bill at L divided by p lies inside .39268 to
.39273. For the conditional energy use the undivided mean.
The positive contraction of the full density gives
x†x ≤ n(1−n) = p(1−p). Hence the *difference* of the
two conditioned guide densities has trace norm at most
one. Since ‖F‖ ≤ 7h, the success mean differs from the
unconditional mean by at most (1−p)7h. Use the lower
admission endpoint and upper neutral calibration here.
This bounds the price on successful trials even with
nonzero energy left on refusals.

R also compares its local store occupancy, the response
of a colour probe and the twenty triangular faces before
and after recovery, on fresh copies including misses.
The [field reader](../two_lane/identity.py) uses the short
phase branch and the independent field unit. The delivered
changes lie within .0005 of −3 and +3 in thirds. All faces
separate the underlying lower from the equal-price colour.
The calibrated flux response and the sign of the occupation
change distinguish a delivery from a vacancy.

The numerical allowances and counting scope are those of
the [local receiver](CLOCK.md). The joint tables use a
multinomial draw and the admission count sums two disjoint
cells. Each event has a binomial marginal. No independence
of those marginals is required.
