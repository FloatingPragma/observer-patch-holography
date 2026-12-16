# How can one home bound stationary work?

[Observers and results](README.md) · [Native columns](native.py) ·
[Scale](scale.py) · [Interval checks](certificate.py)

## What is stationary?

Begin just before the first matching on the [registered
guide](README.md). Let U be one whole period on the
140 words, each specifying a visitor position and one
of 20 neutral words. A stationary preparation is invariant
under conjugation by U. For the three write generators
H₀,H₁,H₂ let Vⱼ be evolution up to the start of write j,
with V₀ = I. Define the active work observable

    W = Σⱼ Vⱼ† Hⱼ Vⱼ / 3.

Each Hⱼ pays the sum of squared active fluxes in thirds
divided by 108 and π/4 times identity minus exchange on
each served edge. Every matching has two edges and the
longest route from X has four edges. Hence 0 ≤ W ≤ 4I,
since the electric contribution is at most 4 × 9/108
for either inventory and the exchanges contribute at
most π. A generator preserves its own expectation during
its write. The change on switching is the following
start value minus the preceding one. Count the return
to the first matching too. Their sum vanishes in a
stationary preparation. Individual switches need work
even when their sum vanishes.

On the least lower line the field contribution is
.07315563 throughout. The three exchange contributions
are .11740833, .03298287 and .05334595. The changes
on switching are −.08442546, +.02036308 and +.06406238.
A stationary preparation restores each position probability
after a period. Every edge is a cut served once, so its
net probability current vanishes and the probabilities
are constant at each intervening write. This is stationarity
on the apparatus. It gives no free dispersion relation.

## Why is the least line unique?

Schur decomposition only proposes columns. For both
stocks the [audit](certificate.py) propagates the
columns with interval operations on the three layers.
For each proposed column v and phase z it checks

    |‖v‖²−1| < 10⁻¹²,    ‖Uv−zv‖² < 10⁻²⁴/2.

A unitary is normal, so the disc of radius 10⁻¹²
around z contains an eigenvalue. The 140 centres have
pairwise separations above .00101 for the lower and
.00006 for the colour. The discs account for every
eigenvalue once. After normalization the component
outside the assigned eigenspace has norm below
10⁻¹²/(.00006−10⁻¹²), by expanding the residual.
For an effect bounded by kI the resulting expectation
error is at most k times that norm by pure-state trace
distance. Allow 10⁻⁶ for each reported eigenvector
work or home probability, including numerical rounding.
The replay bounds the normalized work on each proposed
column within 10⁻¹² by summing squared norms of exchange
differences and the integer flux prices.

Stationary mixtures are diagonal in these simple rays.
The two least work values are .14106801 and .24785240
for the lower, .01936578 and .12756208 for the colour.
Hence the first ray alone minimizes the mean. The
uniform neutral line at each position spans a reducing
space for U since all spectator permutations preserve
the uniform sum. The lowest column projects there with
squared norm above .99 in the audit. Simplicity forces
exact membership. A spatially odd two-state response
requiring an isolated degenerate pair cannot use this
one stationary ray alone.

## A home test with no stationarity assumption

Write pⱼ for the probability of X on eigenray j and
wⱼ for its active work. For the whole lower the
interval checks give

    .506483 ≤ p₀ ≤ .506485,     pⱼ < .49425 for j ≠ 0,
    .141067 ≤ w₀ ≤ .141069,     wⱼ−w₀ ≤ 14(p₀−pⱼ).

The slope and gap are calibration bounds chosen from
the finite spectrum. The check reserves .00004 in the
last inequality before allowing the column errors.
The gap is positive on the whole 140-dimensional
sector. Consequently a diagonal mixture with home
probability p has weight outside the least ray at
most (.506485−p)/.01223. Its excess mean work is
at most 14(.506485−p). No knowledge of the prepared
neutral letters enters these inequalities.

On each copy choose ten independent uniform waiting
times between 0 and 16383 whole periods inclusive.
Use the sum. No measurement occurs during the wait.
For two distinct eigenvalues a,b, the finite geometric
average of (a/b)ⁿ has magnitude at most 2/(16384|a−b|).
Ten averages multiply. A density matrix has off-diagonal
absolute sum at most 139 by positivity and Cauchy. The
mixture therefore differs from complete dephasing in
trace norm by at most

    ε = 139 (2/(16384 × .001))¹⁰ < 1.03 × 10⁻⁷.

Charge the home bound ε and the work bound 4ε. The
[calculation](scale.py) averages independent binary
waits by repeated squaring of the actual period.
The estimate applies to any preparation independent
of these waits. It does not interpret a period as
elapsed time on another clock.

## How to get a high home fraction

The waiting experiment works without selecting a line.
To get a close estimate supply a coherent reference
and a uniform neutral launch at X. Split into 32 equally
weighted arms. Arm j executes j periods against the
same specified reference, then erase the arm difference
by a Fourier transform. At port k the output is

    Σⱼ exp(−2πijk/32) Uʲv / 32.

This assumes coherent control and compensation of
the frozen exterior phases. A free trial with an
unobserved random wait implements a different map.
Use a pilot of 65536 copies at X, seed 2026120202.
Keep the most frequent port, 30, on each of three
successive passes on fresh launches. The cumulative
acceptances are .445736, .387598 and .339038. The
settings use the observed responses. No electron
energy or target ratio sets the pilot or the choice
of port. Filter failure costs a trial. The native
three-write law is unchanged on each active arm.

## Independent comparison after selection

Use 2³⁴ synthetic attempts per setting. Record the
refused preparations as well as both outcomes at X.
The home sample has 2950073502 hits, 2874554269
misses and 11355241413 refusals. Bound the accepted
fraction of hits at two-sided risk .0002 by Hoeffding
conditional on the accepted count. Apply the home
inequalities including the waiting error.

For the other bank take fresh copies at each of the
three starts. One flux pattern per copy gives a field
price. On separate copies ask the exchange sign of
each live link. At odd probability r that term contributes
πr/2. Keep the two signs on separate copies and average
the three start totals. This bank uses seed 2026120202
and the address of holder 1. It does not use a phase,
eigenvector or home probability to convert the readings.
Use the same conditional risk for each of the nine
rates or bounded means and add absolute errors before
dividing by three. The two banks have joint sampling
risk at most .002. These are simulated counts under
ideal apparatus. Allow 10⁻⁸ separately in the numerical
frequency comparisons. The interval spectral proof
concerns the native gates. It does not bound physical
errors of the external filter or the controllers.
