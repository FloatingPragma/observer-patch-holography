# A local electric intervention at the next receiver

## Predict the arrival reports

D₀, D₁ and D₂ use a periodic row. Each receiver resolves
the two terminal signs for the same selected half turn.
Start with every second seat occupied and the spatial
comparison parked. D₀ adds one filtered lower to the first
sign at its own position. This launch is localized by the
source. A second bank repeats the entire procedure without
the additional lower. Other than the extra column both
banks have the same occupied words.

Open the spatial transfer fully for one count. D₁ then
sends every occupied terminal there across a separate
zero-field final link for 16 counts. Each outward reading
increases by three, the other copy decreases by three and
the extra square costs 1/12. D₁ withdraws that load before
the final wait. This is a controlled change of the terminal
routes, with switches charged on the actual occupations.
An endpoint with a tip uses an extension after that tip.
No link carries more than one load. The comparison keeps
the charge at D₁ while changing which local seat receives
it. A colour on an independent link calibrates the price
using 128, 2048 and 32768 counts, two million simulated
trials per setting, seed 821 and tails .01/6. The inferred
lower charge price is .08333264 to .08333378.

For one fixed spin h the [prediction](prediction.py)
uses only the current estimate of m, the neutral gain g
and the colour calibration d. Let R shift forward by one
holder with wrap. The six-slot generator is

    H = [ mI    g(I−Rʰ)  ]
        [ g(I−R⁻ʰ)   −mI ].

During the intervention add d times the projection onto
both signs at D₁. Propagate the three occupied inputs and
then include the extra one. The diagonal of each final
occupied projector is the probability of a click at the
corresponding port. Read the six rates in both banks on
separate trials for each spin and waits 0, 64 and 256.

With T = 1+16+wait and input half widths Δ the amplitude
error is bounded by

    T(Δm+2Δg) + 16Δd.

This follows by integrating the difference of the two
unitary propagators and using ‖I−Rʰ‖ ≤ 2. Each detector
probability is the expectation of the initial occupied
projector in a backwards propagated unit detector column.
Its change is bounded by the same norm error. The forecast
adds 10⁻⁷ for preparation and rounding. The unwanted
amplitude on the prepared low pair comparison is below
10⁻⁹ before spin selection by the
[chart and return filters](../charged_tip/CONTACT.md).
Normalization at a half-turn probability at least 1/4 still
leaves room for input and output errors within that allowance.

## Run the full register

The [replay](local.py) constructs all 720 columns from
signed shifts, individual chart steps, the two positions
and their electric readings. It propagates the 360 occupied
columns and the two alternative extra inputs. The detector
projects onto the actual finite preparation at each site.
Summing the extra probability over the chart and position
instead of using that projection changes each result by
less than 10⁻¹⁰ in the replay.

At each switch D₁ pays the per-seat price times the
occupation just before changing the load. At f = 0 for
the positive spin the unladen bank pays 10 and receives
10.101403. The addition raises the incoming work by
.005795 and the return by .019282. The net bill agrees
with the change of the unperturbed energy expectation of the guide
within 10⁻⁹ per input column. Opening the spatial transfer
has zero initial mean work because each input occupies a
single sign.

| f | Spin | D₀ first sign, predicted excess at 256 | Full replay |
| ---: | ---: | ---: | ---: |
| 0 | + | .1118 | .1122 |
| 0 | − | .1778 | .1783 |
| −1 | + | .5328 | .5332 |
| −1 | − | .5700 | .5703 |

The table shows central differences for one port. The
test compares both underlying probabilities everywhere.
With seed 823 and two million simulated trials per setting,
all 144 frequencies meet the input bounds plus the
simultaneous 99% allowance √(log(288/.01)/(2N)) + 10⁻⁸.
The largest observed deviation from a central probability
is below .00082. Removing the local load gives .2170 on
the first row of the table.

## Change only the occupied exchange sign

The [exchange test](controls.py) compresses the full
generator onto the prepared spin columns and checks leakage
below 2 × 10⁻⁹ in operator norm. A separate calculation
constructs every transition by bringing the two seats
together, using the [controlled fork](../turn_pairs/OCCUPATION.md)
on occupied neighbours and returning the intervening
seats. This supplies the interchange sign on the double.
The implementation requires coherent sorting and an odd
carrier at the fork.

For f = 0, positive spin and a wait of 64, the explicit
20 reference words and 15 loaded words agree with the
squared determinants of the propagated columns to within
10⁻¹⁰ in total variation on the compressed register.
The full register tests the corresponding one-port
marginals. Replacing the two fork paths by identical
returns keeps the one-input rule. The reference law is
unchanged to the same precision but the loaded distribution
changes by .857256. An exchange at the wrap can pass two
other stocks in the first case and three in the second.
This control distinguishes the sign on this array. It
does not derive that sign from an ordinary v4 interchange.
