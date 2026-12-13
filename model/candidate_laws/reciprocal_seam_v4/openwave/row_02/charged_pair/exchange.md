# Which signal did the charge detector weigh?

On the repeated interior **exactly two** lines occur within 1.01
radians of the electric centre for every cell phase K within .01
of π. Both appear after either recorded opening. A phase applied
only where a holder reads the negative charge connects them. The
positive inertia varies by a factor above three between the two
electric settings. Neither line has the exchange sign of the bare
two-label weak singlet on the specified chart.

| Field f | First inverse curvature | Second inverse curvature | Odd sign on second filter | Pulse to first filter |
| ---: | ---: | ---: | ---: | ---: |
| −1 | −.0575221 to −.0575220 | .0575691 to .0575693 | .00064 to .00065 | .19968 to .19969 |
| 0 | −.1741496 to −.1741491 | .1782995 to .1783000 | .00642 to .00643 | .19711 to .19712 |

Inertia here means the inverse second derivative of the angular
frequency at K = π, in sweeps per squared cell. The two right
columns are probabilities conditional on passing the second
detector in the finite simulation. The proof below also bounds
the unprepared spectrum throughout the band. The electric field
and the rest reference are part of the weighing.

[Terminal tests](exchange.py) · [All rates](exchange.json) · [Detector controls](test_exchange.py) · [Interval checks](test_spectrum.py) · [Contact algebra](Reading.lean) · [Replay](README.md#replay)

## What the holders can check

Use the [recorded opening](emission.md#what-the-holders-record)
at 4926 and 4927 on the 200-holder Level 4 path, seed 2026120113,
release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256
`bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
Use fresh copies on the archived wiring and priority order. Each
holder counts five continuing records per sweep including waits.

Let S exchange the lower and upper at the occupied ends. For each
unordered pair of positions the holders compare the two assignments
with relative signs plus and minus. Use the same chart at both
ends. The lower carries −3 thirds. Each comparison includes the
electric writes. For instance, exchange along the route from the
left end to the right, then reverse all but the last step. The
intermediate vacancies return and the link differences telescope
to the path of the new lower location. The coherent sign comparison
requires an apparatus that retains no mark of the route or order.
The minus rate is ‖(I−S)v/2‖². On the strict opening it is one.
Recording the charge side gives ½ for either outcome. A symmetric
input gives zero despite the same individual charge probabilities.

Compare the unfiltered minus rate at counts 0, 5 and 60 without
any calendar conversion. At count five the registered and half
exchange rates differ by more than .008 in probability for each
field and charge side. The [Collider replay](launch.mjs) checks
all 24 readings independently from the electric columns. The
changed law retains the labels, electric writes and visits.

On other copies at count 60 use the [aligned detector](emission.md#read-the-opening-at-a-fixed-point-in-the-visit-order).
At K = π use a rank-one filter for either compact profile. Repeat
it over 26 cells indexed by the **midpoint** of the two occupied
positions, with the phase set by the lower's cell. The midpoint
of x,y belongs to cell floor((x+y)/4). Use cells 36 through 61.
This includes the entire output and both orders of every accepted
pair, with all profile tails through separation 82. The overlap
is the same as in the frequency comparison because the incoming
amplitude vanishes outside its aperture.

Success prepares the filter profile. Retain all misses. On
separate copies ask for the minus sign, or apply a phase π wherever
an odd-index holder has the lower, then test the other profile.
The pulse D multiplies the amplitude by (−1)ˣ, moves no label and
changes no electric write. Compare with omitting the pulse.
The success probability exceeds .00299 per launch for each filter
and recorded direction. With an absolute allowance of 10⁻⁹ per
ideal probability, the conditional transition is between .1971
and .1997 in either direction and below .00000034 without the
pulse. These replies describe a supplied analyser. The following
calculation tests whether two isolated frequencies with this
response exist independently of any filter.

## Why a third line cannot hide in this window

Fix K and fold by the lower's cell. Write A and B for the even
and odd turns on distinct positions, including the waits. Write
F and G for the corresponding turns on two independent labels,
which can also coincide. Let P project onto distinct positions.
Put C = PFP and H = PGP there. The centred independent sweep has
real part at most cos(1.021) by the [separated dispersion bound](emission.md#which-frequencies-require-binding).
This also bounds the compression of the full independent sweep.

In each layer only one shared link per cell changes the rule.
Order its two inputs by the position of the lower. The physical
turn is the charged block L. The independent neutral turn has
diagonal exp(−ig)c and off-diagonal exp(−ig)i s, with g = π/4,
c = cos g and s = sin g. In that link's cell coordinates the
physical block minus the distinct part of the independent block is

    Δ = exp(−ig) [[i s L₀₀, c L₀₁],
                  [c L₁₀, i s L₁₁]].

These are also exactly the two rows of the independent turn into
coincident positions, in lower order. Moving the cell boundary
only rephases and reindexes the rows and columns. The charged
block has transfer probability p from the separated dispersion.
Unitarity gives L₀₀ L₁₁ = (1−p)det L and L₀₁ L₁₀ = −p det L.
Hence |det Δ| = |p−½| and the sum of squared singular values is
one. Dropping the smaller singular value costs at most √2 |p−½|
in operator norm. The [independent calculation](test_exchange.py)
checks both orientations against the full tensor product.

Let Δ₁ = A−C and Δ₂ = B−H. The coincidence rows give
(I−P)FP = J Δ₁ for an isometric relabelling on the affected
outputs. Including the possible return from coincidence gives

    BA − PGFP = (B − PGJ) Δ₁ + Δ₂ C.

Replacing each correction by rank one therefore costs at most
3√2 |p−½| < .0013. The common centring phase does not change this
bound. On the kernel of the resulting rank-at-most-two operator,
the physical real part is at most cos(1.021)+.0013 < cos(1.01).
A spectral subspace of dimension three in the closed centred arc
[−1.01,1.01] would have a nonzero vector in this kernel. Its
real part would be at least cos(1.01), a contradiction.

## Which two lines occur between detector settings?

Use K = π plus −8, −4, 0, 4 and 8 milliradians. The
[interval calculation](test_spectrum.py) takes the finite trial
coefficients as inputs, normalizes them and propagates **all**
exits into the infinite relative coordinate. It bounds residuals
directly. Trust in a finite box spectrum is unnecessary. For each
field and node the two unit vectors v have

    ‖Vv − z v‖ < 10⁻¹⁰,      V = BA,      z = exp(−iω).

Their centred angles ω−5d/2 lie between .878 and .947 and differ
by more than .0229, with d = (6f+9)/108. The distance from z to
the spectrum of a unitary is at most the residual. Each of the
two disjoint neighbourhoods must contain spectrum.

Only a lower hop in the odd layer changes the cell. The hopping
part is √p times a unitary between the two parities. On distinct
active links the upper turn is unitary and on a shared link the
hop exchanges the two labels. Thus changing K by t changes V
in norm by at most √p |t|. Every tested pitch lies within .002
of a node, giving residual below .00142 there, or angular distance
below .00143. Both neighbourhoods stay inside the arc without
meeting. The dimension bound proves that each contains one simple
line. Ordering by angle identifies the same branches throughout.

For a normalized trial the norm outside its own line is bounded
by the residual divided by the chord distance to the other
spectrum. The latter is at least 2 sin((.0229−.00143)/2).
The trial lies within .067 of the exact unit vector after choosing
phase. For either aligned sharp opening the trial overlap exceeds
.278 in magnitude. Each line therefore gets probability above
.0445 at every pitch in the band. The two trials have charge pulse
matrix element above .382 in magnitude. The exact transition
probability exceeds (.382−2 × .067)² > .061.

A bound for **any superposition** follows by projecting onto both
lines together. At a node the two trial vectors have overlap
below 10⁻⁸ by unitarity and the two residuals divided by their
chord separation. Hence the coefficient 1-norm of a unit vector
in their span is at most M = √(2/(1−10⁻⁸)). Outside the two
lines the chord distance from either trial frequency is at least
2 sin(.063/2). The projection from the trial plane onto the
orthogonal complement of the exact plane has norm at most
M × .00142/(2 sin(.063/2)) < .032. The two planes have equal
dimension, so this also bounds the norm of the difference of
their projections. Indeed the overlap matrix and its adjoint
have the same smallest singular value.

* The trial plane receives amplitude at least
  .278 √(2/(1+10⁻⁸)) from either opening by the upper Gram bound.
  Subtract .032, square and multiply by .01/π for the uniform
  translation measure. The two lines account for more than
  **.00041 of the full launch** on either setting. This uses
  the specified turns. The [count bound](emission.md#a-lower-bound-from-thirteen-stops)
  of .00028 uses separate return banks with a sampling allowance.
* Beyond seven links each trial has norm below .105. The
  probability there for any unit vector of the exact plane is
  below (M × .105 + .032)² < .033.
* The odd norm at a node is below .081 for either trial. In
  lower-cell coordinates S also translates by the upper's cell
  j = floor((x+r)/2), where x is the lower parity and r the
  signed separation. The phase changes by at most .002 |j|
  between the node and the actual pitch. Since ‖j v‖ < 1.36,
  the odd projector costs at most .00136 extra in norm. The
  exact plane gives minus probability below
  (M × (.081+.00136) + .032)² < **.023** in the aligned chart.

These probability bounds apply pointwise, hence also to packets
supported on this band and these two lines when the measurement
preserves K. A localized opening also populates other frequencies.

## Weighing at zero velocity

The even layer is symmetric and the odd layer transposes under
K ↦ −K. Transposing reverses the order of the two layers, which
is a unitary similarity. Transposition preserves the spectrum
by complex conjugation of the adjoint. The two simple angles
are even around π. The entries depend analytically on the cell
phase in operator norm. A small contour around either isolated
line gives an analytic projection by expanding the resolvent
in a norm-convergent geometric series. Both first derivatives
vanish at π.

For a normalized exact vector u of eigenvalue λ choose the
phase so u′ is perpendicular to u at π. Differentiating gives

    (V−λ)u′ = −V′u,
    λ″ = ⟨u, V″u + 2V′u′⟩,
    ω″ = −Im(conjugate(λ) λ″).

Both operator derivatives have norm at most one by the single
crossing. At π the trial error in the eigenvalue is below 10⁻¹⁰
and the distance between u and v is below 10⁻⁸ by the isolated
line bound. The [check](test_spectrum.py) solves for a finite
trial derivative w and verifies on the full relative line

    ‖w‖ < 21,    |⟨v,w⟩| < 10⁻⁸,    ‖(V−z)w+V′v‖ < 10⁻⁸.

On the exact perpendicular space divide the residual, including
the errors in v and z, by the spectral distance above .022.
Along u use the overlap bound. This gives

    ‖w−u′‖ ≤ (2 × 10⁻⁸ + 21 × 10⁻¹⁰)/.022 + 22 × 10⁻⁸
           < .0000013.

Replacing λ,u,u′ by z,v,w in the curvature costs less than
.000005. The trial second derivative vector has norm at most
43, so the error is bounded by 43 × 10⁻¹⁰ + 44 × 10⁻⁸ plus
twice the derivative error. Inverting the resulting intervals
gives the table. The [measured finite differences](emission.md#two-frequencies-and-a-weighing-from-that-same-opening)
use a step of .004. A finite difference need not contain the
derivative in its detector error interval.

## What this excludes

With the [supplied common weak chart](../../../CELL.md#complete-response-on-this-contact),
the two singles carry the same doublet action. At fixed occupied
ends the alternating combination of its two directions transforms
by the determinant, one for SU(2). The symmetric combination
belongs to the triplet. This identification uses the stated
coherent path comparison. It excludes a **pure bare singlet**
for any signal confined to these two lines in this chart. The
unmarked strict opening passes the same sign test. The negative
charge alone cannot distinguish these preparations.

The [current test](impulse.md) relates the pulse probability and
the measured frequency gap to an independent charge reading.
The pulse mixes the two lines. Counting them as two separately
conserved particle labels under this intervention fails. Internal
label exchange does not test spatial spin or exchange of two
identical particles. Different dressing or a different comparison
path requires its own records. The repeated interior calculation
does not extend the finite flight time. All comparisons retain
the same two stock units, so a common price per stock cancels.
These data supply neither a unique electron identification nor
an absolute rest-energy calibration.
