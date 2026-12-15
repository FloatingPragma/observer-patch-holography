# Which readings distinguish a price shift?

## D opens two filled holders into two empty ones

D starts with the word 5500, where 5 denotes a lower and 0
a vacancy. The outer electric readings start at zero. The
middle reading starts at f. D books one ordinary middle pulse,
t simultaneous holds on the disjoint outer links and a
second ordinary middle pulse. This is a supplied schedule.
The three electric squares accrue on every visit.

D retains both charts. The first carries the conjugate
preparation. When one lower has crossed, the left link
carries a vacancy relative to two filled holders and the
right link an addition relative to two empty ones. When
neither or both have crossed the outer exchanges are idle.
The terminal words, in order, are

    5500    5050    5005    0550    0505    0055.

The middle reading is f+3n with n = 0,1,1,1,1,2. The outer
squares sum to 9k with k = 0,0,1,1,2,2. After removing the
common initial field the electric work is d(k+n²+2fn/3).
A middle exchange interchanges the first two and last two
words. It fixes the others.

The [single-link prediction](forecast.py) uses the measured
g, d, phase m and occupation r. On each intermediate leg
rotate by arcsin(√r), propagate the two lines m and 2g+d−m
and undo the rotation. Both legs acquire their own phase.
Include the middle field once. The [full replay](four.py)
instead builds the exchange from the signed permutations
and pays the three squares from the enumerated physical
words. It propagates six words with two 60-slot charts,
keeping all 21600 amplitudes. The arms use a transposed
right action on their joint coefficient matrix. Their
preparation agrees with the ideal two-column description
within the [flag error](CONTACT.md).

| f | t | Predicted return interval | Replay | Remove m on each leg | Bare outer links |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 8 | .21363 to .22415 | .21875 | .17140 | .43400 |
| 0 | 64 | .00651 to .01791 | .01210 | .20168 | .61110 |
| −3 | 64 | .42223 to .43363 | .42864 | .09398 | .00322 |

Return here means word 5500. D also tests the other five
words. At f = 0 and t = 64 the probability of 0055 is
.011296. The overlap probability with the prepared low
pair is .958673. A separate launch of that pair recovers
the same probability for the reverse projection onto the
initial column. The pair probe uses the complex conjugate
of the accepted lower on the left. The four switching works
sum to the change in field work on every booking in expectation.

Let Δ denote the half width of an input interval and α the
rotation angle. Each pulse costs at most 2Δg+6Δd in
operator error. Each leg contributes at most
2Δα+t(2Δg+Δd+Δm) by the unitary difference bound.
The middle hold adds at most tΔd. The sum bounds the
change in any event probability. The forecast adds 10⁻⁷
for preparation and rounding. D uses two million simulated
trials per booking with seed 787. A simultaneous Hoeffding
allowance √(log(36/.01)/(2N)) plus 10⁻⁸ covers all 18
frequencies at 99%. The calibration has a separate 1%
risk, so the joint bound is at least 98%.

The comparison with both prices shifted down by m is a
changed law run with the same records. Giving the two
legs **opposite** shifts leaves their sum and every word
unchanged. A pair alone cannot determine either price.
The separate clocks use a supplied parked reference.
An offset shared with that reference is also invisible.

## C uses only arrivals

C holds a single lower at home with a side tip for t counts.
C then offers one bare middle pulse and asks the neighbour
to record arrival. The [calculation](flight.py) uses the
actual four positions and the charges on all three edges.
A records the home-to-tip field f = −3, 0 or 3. At these
fields the prepared column has differences λd with
λ = −1, 1 or 3. At negative difference C follows the same
prepared column even though another column lies lower.

The arrival probability is

    p(t) = p(0) [1−g²(1−c²) sin²(Ωt)/Ω²],
    Ω² = g²+λgdc+λ²d²/4.

The first three probabilities determine
z = cos(2Ω) = (p(0)−p(2))/(2(p(0)−p(1)))−1.
Use 0 < Ω < π/2 for the declared range of biases and
exchange rate. For a,b,e measured at t−1,t,t+1, the vector

    (2b−a−e, (a−e)√((1−z)/(1+z)))

points at 2Ωt. C propagates count intervals through both
components and intersects the angular disks over integer
windings. The centres are 4, 16, 64, 256, 1024, 4096 and
16384 counts. Four million simulated trials per setting
with seed 797 give a simultaneous 99% Hoeffding allowance
of .00109403 for 72 rates including 10⁻⁸ for preparation.

Let a,b,e now denote the three squared frequencies in order
of increasing field. The [inverse](Reading.lean) gives

    8g² = 3a+6b−e,    2gdc = b−a,    2d² = e+a−2b.

C recovers g between .785396 and .785400, d between
.083298 and .083367 and c between .808651 and .809403.
Using the specified trace 2g+d gives .007570 to .007612
for g+d/2−√b. The trace is an assumption of this inference.
Adding a scalar during the wait changes no arrival count.
The [control](test_transfer.py) subtracts the full low
price and reproduces every arrival. C measures a frequency
splitting independently but cannot fix the energy origin.
