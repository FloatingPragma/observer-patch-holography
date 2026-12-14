# Which part of the price is electric?

## The two positions

A and B book a [v4 link](../../dynamics.py). A holds a lower
and B holds a vacancy. A records f outwards and B records −f.
If the lower crosses, A records f+3 and B records −f−3. For
a vacancy relative to two filled holders the changes reverse.
An upper gives zero change. Let F₀ and F₁ be A's initial and
final readings squared and divided by 108. Write d = F₁−F₀.
For either charged preparation at f = 0, d = 1/12.

Use the [signed chart slots](../chart_links/CHARTS.md). P
takes one right step around the chosen five-step circuit.
B₀ is the Hermitian half turn on the same 60 slots. Use its
conjugate for the vacancy. Put C = (P+P†)/2, D = (P−P†)/2.
The [alternative](tip.py) compares a forward step P on
crossing and the inverse step on return, in the sum and
difference basis of the two ends. Its exchange and price are

    S = [  C   D ]       H = g(I−S) + g diag(I−B₀,0)
        [ −D  −C ]                     + diag(F₀ I,F₁ I).

The two columns denote home and tip. The field acts in the
physical positions. Each position includes the corresponding
pair of electric records. The mixed contact is a design choice.
It changes the ordinary bare exchange even on an upper. The
half turn acts at home alone. Its simultaneous use is a separate
resource for selecting a lowest pair. It can be disabled on the
prepared columns without changing their evolution.

## Why the charge selects two columns

P⁵ = −I on the weak inputs. Consequently C ≤ cI with
c = cos(π/5). Since C and D commute and C²−D² = I, S² = I.
Remove the positive half-turn term and subtract
(F₀+g+d/2)I. The square of the remainder is

    (g² + d²/4) I + gd diag(C,C).

For d positive the lowest possible price above F₀ is
m = g + d/2 − Ω, with Ω² = g²+gdc+d²/4. The common space
Cx = cx, B₀x = x has dimension two by the
[integer certificate](../chart_links/exact.py).
Write s = sin(π/5) and y = −Dx/s. The home column x and
tip column y have relative price matrix

    [ g(1−c)        −gs  ]
    [   −gs     g(1+c)+d ].

Both columns have zero half-turn penalty. Its lower root
attains the bound. Equality for the full operator forces
C = c on both positions and B₀ = 1 at home. The off-diagonal
map is invertible there, so every lowest vector is obtained
this way. With g = π/4 the relative price and tip probability are

    m = gd(1−c)/(g+d/2+Ω) = .007591569585
    r = (1−(gc+d/2)/Ω)/2 = .08688882185.

B reads .00724073515 in the field and .00035083443 in the
exchange. An upper has d = 0 and zero price on the prepared
pair. Its full zero space is larger. On each colour the constant
home column has zero price since both chart returns fix it.

The [spatial turns](../chart_links/CHARTS.md) act from the
left and commute with D. The two positions therefore carry
the same spatial action. The prepared lower gives a negative
full turn. Its three half-turn means are −.5, −.809017 and
−.309017. Copying the chart slot leaves the tip probability
unchanged but reduces the spatial weight from one to 1/15.
The work rises to 1.509795. The spatial test uses the
[four-dimensional signed subspace](../charged_words/SPIN.md)
before the home flag selects the pair.

The [spectral controls](test_tip.py) count 24 lowest columns
without the half turn. Reversing the lift preserves the port
names but gives six lowest columns at .01573185 with zero
spatial weight. For a lower at f = −2, d is negative.
A tip column with P = −I attains the full lower bound d
of −1/36. The prepared spatial column then lies above it.
The positive-d selection has no extension to this bias.

## A clock and a work meter

A uses the [two chart flags](../chart_links/source.py) on
a sharp slot. The 128 pairs of comparisons give yield 1/30
to the displayed precision and trace-distance error below
4 × 10⁻¹¹. The [clock](tip.py) compares a live hold with
a parked one for an even count t. In the parked arm A lets
the field act for t/2, flips both material and electric
positions, waits t/2 and flips back. This gives the same
phase to both positions. A second identical cable starts
at home. It executes this echo on the live arm and stays
at home on the parked arm. Its return cancels the average
phase. The relative operation is exp(−it(H−F₀I)).
The two flips on each echoed cable have opposite work for
each input position. The coherent control and reversible
flips are supplied. No claim is made for the cost of
building or resetting the controller.

A keeps the sum outcome at t = 2 eight times. The yield
on a chart success is .9126903. For every first refusal the
replay retains its probability and three unnormalised work
terms. The total including successes equals the input work
since the two flag operators commute with H and their
squared norms sum to identity. The ratio of unwanted to
wanted amplitude on the ideal column is

    √(r/(1−r)) |cos(g+d/2+Ω)/cos(m)|⁸ < 4 × 10⁻¹⁰.

The neutral high component vanishes after one comparison.
The replay keeps the finite preparation. A probability
allowance of 10⁻⁸ covers replacing it by the ideal line
in the phase comparisons, even for long exposures, by
unitarity and the bound on the chart error.

B measures separate copies. Let p and q be probabilities
of the negative exchange sign and the negative home half
turn, respectively. All tip events contribute zero to q.
The work above the initial field is 2g(p+q)+dr. A reads
the real and negative imaginary quadratures of the echo at
2, 32, 512 and 8192 counts. A intersects the angular disks
over all windings in [−π/2, π/2]. The selected zero-field
branch is in this range by 0 ≤ m ≤ d. The
[meter](meter.py) rejects missing or multiple windings.

For g the calibration uses neutral bare arrivals sin²(tg)
at 1, 63 and 1023 counts. A colour gives the sum-port rate
(1+cos(td/9))/2 at 128, 2048 and 32768 counts. The first
readings assume the instrument ranges 0 ≤ g ≤ π/2 and
0 ≤ 128d/9 ≤ π. The measured chart sum rate is (1+c)/2.
There are two million simulated trials per setting with
seed 773. Two one-sided binomial inversions at .01/80
per tail cover all 40 rates by the union bound. Numerical
endpoints include a 10⁻¹⁰ probability allowance. These
intervals account for sampling under the declared instruments.
They do not estimate the error of transferring the model to
a laboratory.
