# What do two homes weigh after transferring a lower?

[Protocol](PAIR_PLAN.md) · [Charged and neutral readers](pair.py) ·
[Opening the gateway](lifetime.py) · [Port response](README.md) ·
[Electric controls](WORK.md)

**The signed response tends to 7/36 in magnitude.** Both
homes can predict it from the neutral cell. It measures
the interaction with a prepared voltage. The energy of
the transfer can change sign while the response stays
fixed. Reopening the gateway also makes the single
transfer unstable.

## Reversible preparation and return

Use home 0 port 3 and home 16 port 0 on [the Level 1
preparation](../README.md#what-was-observed-in-the-simulations)
of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The simulation verifies the enrolled gateway. Supply
two addressable cells on a replica. Initially fill
the twelve ports at 0 with lowers and leave those at
16 vacant. Keep this stock reservoir and the external
charge balance as reference inputs.

A dressed full swap on the gateway creates a vacancy
at 0 and transfers a lower to 16. The vacancy carries
a deficit relative to the filled reference. The two
changes have opposite charge and preserve total load.
The preparation supplies no positron designation.
Each side counts its own local attempts. An exchange
of a vacancy with a lower on the filled side moves
the vacancy and writes the opposite of the field
change for a lower moving the same way on the empty
side. Closed contacts of identical stocks leave both
readings alone. The terminal laws on both sides are
therefore the same K as for the neutral pilot.

Keep the gateway closed during this service. Use the
[shortest path correction](WORK.md#a-bounded-alternative-on-the-same-terminal-records).
After the stop, retrace the final path with full swaps
on each side and then undo the gateway transfer. The
calculation checks every possible terminal shortest
path with both charge signs. It restores the material
and electric readings including the preload. Retain
the public and private records. The physical strokes
reverse. Erasing a measurement history would be a
separate operation.

For initial gateway field f the transfer adds three
units of flux. It costs ((f+3)²−f²)/18. For f equal
to −3, 0 and 3 the respective changes are −.5, .5
and 1.5. Include f²/18 as initial field work and
recover the signed change on reversal. A separate
lower can preload the gateway on blank cells for .5
internally plus one for its external source and sink
links. The twelve original lowers and any operations
that fill or reset the stores are outside this price.
For a blank gateway and no measuring voltage the
late mean stored excess on the corrected apparatus is
.5+2(.75) = 2. It includes both internal fields and
the gateway. The uncorrected fields keep gaining work.

## Why the same number is seen with either correction

Use the [voltage preparation](WORK.md#how-is-the-voltage-applied)
on empty hardware before filling the cells. Choose its
starting port v and a uniform other end, independently
of the probe. Retain the internal field when loading
the reservoir. Compare both polarities and both routes.
Read the entire internal electric change through the
stop. The difference of the two means divided by two
is the inner product of the mean voltage and mean
probe current. This follows by expanding the two
squared fields. The trial populations are independent
of polarity because the meter never vetoes a payment.

Let i be the port where the mobile excess starts.
The sign s is positive for the added lower and negative
for the vacancy. Before any correction the mean
accumulated current in units of three is

    s Bᵀ (I + K + … + K^(t−1)) eᵢ / 60.

This gradient has divergence s(I−K^t)eᵢ. The corrected
mean is the same gradient by the shell argument.
Since the mean voltage has divergence eᵥ−1/12 on
the twelve ports, the signed work is

    s Cₜ(v,i),       Cₜ = L⁺(I−K^t).

Here L⁺ inverts the cell Laplacian on centered vectors
and vanishes on constants. The route and correction
do not enter the mean. At v = i the limiting diagonal
is the trace divided by twelve by symmetry. It is

    [3/(5−√5) + 5/6 + 3/(5+√5)]/12 = 7/36.

No powered contact occurs during a pause, so no
additional work accrues then. The measured constant
compares fields accumulated during service. Adding a
common energy to every lower changes neither the
transfer contrast nor the terminal records, since
their total number is fixed.

## Independent prediction and uncertainty

The [calibration](pair.py) uses the centered neutral
24-attempt table alone. On the nonconstant subspace
send each measured eigenvalue x to

    (1 + x^(1/24) + … + x^((t−1)/24))/60.

This forecasts the integrated reading at all twelve
voltage positions. Bound the derivative of each term
on the measured spectral interval enlarged by ε from
the [terminal error calculation](README.md#calibration-errors-and-replay).
Multiply the summed bound by ε. To see the Frobenius
estimate, take a true eigenbasis on the left and a
measured one on the right. Each entry of the difference
of the two matrix functions is the corresponding
original difference times a scalar divided difference.
The derivative bounds that multiplier. The charged
histograms instead use their full shortest path weights,
the voltage path and the actual difference of squared
integer fields. Each price lies between −6 and 6.
The per-arm Hoeffding radius for N = 2^44 simulated
trials is below .00000937 at risk 10⁻⁹. It also
bounds the half difference on the joint event.

| Attempts | Home 0 | Home 16 | Blank internal energy per side |
| ---: | ---: | ---: | ---: |
| 24 | −.158160 | .158159 | .534593 |
| 36 | −.175981 | .175981 | .629231 |
| 48 | −.184526 | .184526 | .681754 |
| 96 | −.193464 | .193464 | .742925 |
| 192 | −.194434 | .194434 | .749924 |

The two middle columns are simulated readings at the
launch port on the first voltage route. Across both
routes and all ports the combined error budget is
below .000024. The last column is the calculated
electric mean without a voltage. In particular the
same signed reading coexists with distinct initial
gateway costs. It cannot determine a rest energy.

## What changes on opening the gateway?

Use a fresh offer after both homes have counted t
attempts since preparation. For a first opening let
r = (K^t)ᵢᵢ. Both markers are at their original ports
with probability r². A fair exchange then returns the
lower with probability 1/2. When neither marker is
there the gateway can transfer an additional lower.
When just one is there the loads agree. Thus the
probabilities of a return and a second transfer are
r²/2 and (1−r)²/2. On the blank preparation they change
the gateway energy by −.5 and 1.5 respectively.
Every opening admits positive payments.

For repeated service stop at the first change of pair
count. For the unnormalized distribution X on the two
ports, advance to (K^t)ᵀ X K^t. Halve entries where
the two tests for being at the respective gateway
agree. Keep the others. Sum the discarded halves
separately. An independent calculation uses the four
distance shells on each side and the sixteen-state
survival matrix S. The mean offers through first exit
are the initial component of (I−S)⁻¹1. The minimum
one-offer probability of exit over all starting
pairs exceeds .334 at spacing 24 and .400 at spacing
48. This gives geometric upper bounds tending to zero.

| Attempts between offers | Mean offers | Survive 1 | Survive 4 | Survive 8 | Survive 16 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 2.64787 | .665096 | .140645 | .016556 | .000229 |
| 48 | 2.42491 | .599843 | .116348 | .012989 | .000162 |

The table shows calculated probabilities. The simulated
three-outcome samples at stops 1, 2, 4, 8 and 16 agree
within .000000781 per frequency. At spacing 24 the
probability of a second transfer before a return by
offer 16 is .968773. This test mostly sees additional
transfers. It cannot be used as evidence for decay of
an identified particle.

As a distinct control, continue the fair write at
every occupancy without any path correction. The
expectation of each incident port after an offer is
the average of the two incoming occupations, even
with many lowers present. Thus each interval applies
two copies of K^t followed by one gateway averaging
matrix. With or without the initial transfer the
limiting expected number at home 16 is six. Indeed
the product is doubly stochastic and its square is
strictly positive. After 16 offers at spacing 24
the two means are still 4.4210 and 4.1625. The
occupations can retain a bias well beyond the typical
first exit. Earlier records, fields and other
correlations are outside that mean comparison.
