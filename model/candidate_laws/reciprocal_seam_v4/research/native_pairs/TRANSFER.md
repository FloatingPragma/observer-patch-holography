# What travels to a different contact?

**The same lower reaches a second receiver with a measurable excess
above a fresh preparation there.** The field accounts for the change
in work. The original sharp phase depends on which contact is live.

| Source → destination | Leave tip rate fixed | Prepare afresh | Predicted after two releases | Simulated counts out of four million |
| --- | ---: | ---: | ---: | ---: |
| 0 → −1 | .47351 | .49116 | .50882 | 2035244 |
| −1 → 0 | .49116 | .47351 | .45590 | 1823158 |
| 0 → 0 | .47351 | .47351 | .47351 | 1892849 |
| −1 → −1 | .49116 | .49116 | .49116 | 1966454 |

## Carry the charge

A and B use the five holders in order A tip, A home, relay, B home,
B tip. Each home reads outward to its tip, initially f and h. From A
home to B home the successive fields read −1, −2 before transfer.
A uses the [filtered positive contact](MOTION.md) and keeps all refusal
counts separately. B starts empty. On accepted branches the parties
book whole swaps on links 1, 2, 3, 0, 1, 2, 3 numbered from zero along
the chain. They book no intervening free release. The booking maps
home to home and tip to tip with no reading of the occupied position.
Reversing the bookings before release recovers the launch.

Both columns restore the source link to f. The two middle fields become
2, 1 with unchanged sum of squares. The last reads h or h+3. The
[tree replay](transfer.py) retains all four links on both columns of
one v4 sector and compares the work banks at the two ends. B counts
releases of the destination contact after receipt. The parties compare
the preparation, route, completed count and final tip report. Reading a
route field that distinguishes the two columns would change this test.
Erasing the coherence on arrival predicts .52647 and .50879 in the two
crossed cases at count two. Both fail.

## Predict the tip

Put d = (1+2f/3)z and e = (1+2h/3)z, where the independent colour
reading fixes z. Let a² = g²+d²/4 and b² = g²+e²/4 with g from the
neutral contacts. The lower line on A has Bloch vector (g,0,d/2)/a
in the ordered home, tip basis. At B the traceless generator is
−gX−eZ/2. Rotating that vector about (−g,0,−e/2)/b by 2bt and
subtracting its last component from one gives twice the tip rate

    p(t) = 1/2 − d/(4a) + g²(d−e) sin²(bt)/(2ab²).

The [forecast](transfer_plan.py) uses the calibration midpoints.
For calibration half widths Δg and Δz write D = Δg+Δz/2. Normalizing
the launch vector changes it by at most 2D/.78 since its length
before normalization is at least .78. The rate changes by at most
D/.78 from this source. Integrating the difference of the two unitary
evolutions gives a further rate error at most 2tD. On the checked
range the high to low amplitude ratio starts below 1.1 and contracts
by a factor below .72 per filter round. The rate allowance 10⁻⁸ covers
the remaining amplitude after 72 rounds and numerical rounding in
this short comparison.

All sixteen forecast intervals lie inside the respective count
intervals at 0, 1, 2 and 4 releases. Equal-tailed exact binomial
intervals share .01 error probability over the sixteen simulated
banks. Together with the [clock and colour](MOTION.md) families the
union bound gives at least 97% simultaneous coverage under their
calibration, independent trial and preparation assumptions.

## Where did the work go?

The exchange mean is unchanged across delivery. The difference in
electric work in phase units is (e−d)p(0). The first bank at B fixes
p(0) independently of A's addition clock. Add the switch work to
that clock and subtract the price for a fresh launch at B.

| Transfer | Switch work | Excess above the destination line |
| --- | ---: | ---: |
| 0 → −1 | −.026349 to −.026253 | .000447 to .000543 |
| −1 → 0 | .027217 to .027314 | .000421 to .000518 |

The excess is the mean cost of populating the higher destination
line. The calculation compares the two endpoint work readings.
It leaves the intervening controller and its energy supply open.

A common term per lower on **all** seats including storage adds
the same phase to each path of this fixed-number comparison and
the same work to each endpoint. No tip rate, switch difference or
addition relative to storage would detect it. These tests resolve
an apparatus response. They cannot decide whether a common
contribution to rest energy exists. A comparison that changes the
number of excitations must also account for what supplied them.
