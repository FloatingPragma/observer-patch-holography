# Can the current predict the paid recoil?

## Start at one sharp slot

The [timed launch](delay.py) is an alternative to selecting
the two chart flags. A starts with one lower in a sharp home
slot, with the spatial transfers parked. The first terminal
sign is empty before the launch. The other remains filled.
No eigenvalue or spin analyser is used in this preparation.

Use the calibrated electric difference d. Set N to the
number of whole counts in three electric periods, namely
floor(6π/d). The two ends of the colour calibration give
the same N. Prepare sixteen independent coherent delay
registers uniform on 0 through N−1. Release the lower from
the store so that its active time is the sum of the digits.
All branches finish at count 16(N−1) after the preparation
event. The filled second sign and common parked comparison
contribute the same phase on every branch. A must preserve
the coherence of the delay choices and route the release
without leaving another copy of its time.

Read each digit in its uniform port or its complement.
Each retained uniform port applies the average K of the
first N powers of exp(−iM), starting at the identity.
This follows by summing that digit and holds with the other
digits unobserved, since the powers commute. The first
refusal at digit j has probability ‖Kʲ⁻¹x‖²−‖Kʲx‖².

| f | N | Final count | Joint acceptance |
| ---: | ---: | ---: | ---: |
| 0 | 226 | 3600 | .00054329 |
| −1 | 678 | 10832 | .00041361 |

The implementation sums powers by doubling. A separate
spectral check uses |sin(Nλ/2)/(N sin(λ/2))| per digit.
For all sixty home slots the amplitude outside the lowest
pair after normalization is below 3 × 10⁻¹⁰ in the replay.
For the identity slot the difference from the prepared
column up to phase is below 5 × 10⁻¹⁰. Repeating the
current test gives the same rates to within 10⁻¹².
Omitting the home half turn leaves spatial weight 1/6.
The three-period window and repetition count are instrument
choices tested on this construction. The protocol is a
postselected release with a supplied clock.

## An immediate push

A fills the second sign and prepares one additional lower in
the first at zero pitch. On a calibrated copy the
[chart and return filters](../charged_tip/CONTACT.md)
prepare the low column. They keep each first refusal.
A then projects onto either spatial half-turn flag h = ±1
on axis one. The yields are 1/4 and 3/4. Use equally many
accepted trials for each flag. A second bank repeats the
experiment with the same filled reference and no addition.

A advances the phase of each forward step by p and the
backward step by −p with opposite exponent conventions.
The forward amplitude receives exp(−ip). At zero pitch on
the selected pair the [transfer](CONTACTS.md) is

    D = g(1−exp(−ihp)),     E² = m²+|D|².

At t counts put b = sin(Et)/E. From a first-sign input
the amplitudes are cos(Et)−imb and −iD* b. Filled seats
also respond. Subtract the unladen occupation from the
loaded occupation for the same detector on fresh copies.
A sum of orthogonal occupied projectors changes by exactly
the propagated extra column's projector. This subtraction
retains Pauli blocking. Both loaded ports in this experiment
are filled, while their reference rates vary with the push.

A reads the second sign. B compares the two signs at the
positive port of J/g, where J has upper-right entry
ig h exp(−ihp) and its conjugate below. Take twice the
difference of B's occupation rates minus one. The
[continuity test](controls.py) verifies this current on
the full three-site register. At each site the Heisenberg
derivative of occupation equals incoming minus outgoing
link current. The sum of the link currents restricted to
the uniform input is J. This gives B's comparison a
transport interpretation independent of the fit.

Let z and j be A's excess and B's normalized current,
averaged equally over the two h. The term in the current
proportional to h b cos(Et) cancels. The remaining records
satisfy

    z = 2g²(1−cos p)b²,     j = 2gm sin(p)b²,
    m/g = (j/z) tan(p/2).

The [reader](push.py) requires a resolved positive response.
It receives the counts, the neutral calibration of g and
the dial measurements alone. Neither a charged clock nor
a guessed winding of E enters the inversion.

A and B use t = 128 and a nominal p = π/512. The supplied
phase plate is calibrated on a reference path through 1,
16, 256 and 4096 applications with two quadratures. Intersect
all windings starting in [0, π/2]. Neutral transfers at 1,
63 and 1023 counts fix g on its first rising branch and then
two resolved branches. The 27 rates use four million simulated
trials each with seed 809. For the three neutral rates use
two one-sided binomial inversions at .01/54 per tail. For the
other rates use ε = √(log(54/.01)/(2N)) + 10⁻⁸. The resulting
rectangle has half widths 2ε for z and 4ε for j.

| f | z | j | Inertia from the two flags |
| ---: | ---: | ---: | ---: |
| 0 | .239309 | .754545 | .012142 to .012494 |
| −1 | .321856 | .349179 | .004160 to .004317 |

## C applies a different push

C uses the plate twice per step and turns it on gradually.
A and B [predict](push.py) the positive-line recoil

    W = 4g² sin²(p) / (√(m²+4g² sin²(p)) + m).

For its lower endpoint take the lower speed and angle and
the upper rest reading. Reverse the choices for the upper
endpoint. This prediction concerns the isolated line.
Finite preparation and sweep errors require separate checks.

The [independent replay](sweep.py) starts with every second
seat filled on the periodic three-site guide. It also
prepares a copy with one extra uniform lower. First open
the spatial transfer from zero to full exposure. Then
advance the plate from zero to twice the setting. Each
stage takes 4096 holds of eight receiver counts. Step i
uses 3a²−2a³ with a = i/4096. The unused exposure takes
the opposite idle comparisons of the same total strength.
There is no change in the common price of ten comparisons.
Each switch contributes the expectation of the generator
difference immediately before it. Every hold conserves
the selected generator.

The replay constructs the internal block from the two
chart paths and the physical field. It resolves all 120
internal columns and three pitches. A separate 720-column
site propagation checks the reduction. Opening the guide
leaves .007816 and .066630 expected positive occupations
in the two reference preparations. They remain in both
banks. At f = 0 the cumulative controller works including
opening are −184.591175 and −184.586498. Their difference
is .00467739. At f = −1 the difference is .00737483.
The maximum mean work residual is below 10⁻⁸ in the replay.

## C also compares a parked lower

Split a stock coherently between the store and the tested
column x. Use the same filled background on both paths.
On withdrawal remove that column from the second sign before
the coherent comparison. Write z for the return amplitude
of x during the hold. Four terminal rates at relative phases
0, π, π/2 and −π/2 have common background and signal terms

    |z+1|²/4, |z−1|²/4, |z−i|²/4, |z+i|²/4.

The two differences read Re z and −Im z. For the moving
comparison the receiver uses the prepared outgoing column
of the sweep as its analyser, requiring the inverse
preparation. Other filled columns contribute equally to
opposite analyser choices. On withdrawal their contribution
is (1−|z|²)/2. The signed frequency of withdrawal reverses.

The [clock](balance.py) uses 8, 64, 512, 4096 and 32768
counts. The initial interval [−π/16, π/16] covers the selected
rest and swept prices by m ≤ d, the dial range used here
and the neutral gain. The reader rejects missing or multiple
windings. It uses two million simulated trials per setting
with seed 811. For 120 rates take ε = √(log(240/.01)/(2N))
plus 10⁻⁸. Bound the direction error by a disk of radius
2√2 ε + .000002. The last allowance covers twice the
unwanted spectral weight. The replay verifies it from the
prepared column outside the lowest pair and the negative
weight after the sweep. The larger negative weight is
1.44 × 10⁻⁷. The analyser uses its actual finite column.

The clock differences and measured switching work agree
within the reported count intervals. An offset μ on both
active signs relative to the store shifts the addition
cost to m+μ and withdrawal to m−μ. In this one-parameter
family the two clocks bound |μ| below 1.5 × 10⁻⁷ at
both settings. The [offset control](controls.py) extends
each active seat by a final link starting at −1 while
leaving the store alone. Its added 1/36 reverses the sign
of the withdrawal cost. It preserves the pair price and
changes the full impulse propagator by only a common phase.
The control holds inventory fixed. The clocks test the
specified common reference. No absolute origin is inferred.
