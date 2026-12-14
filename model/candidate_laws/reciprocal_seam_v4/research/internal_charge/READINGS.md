# Which readings distinguish the charge?

## Guide and directions

Use one triple of commuting spatial half turns from the
[five frames](../charged_ring/SPIN.md). The signed lifts square
to −I and anticommute. Multiply two by i to obtain Hermitian
involutions A₁ and A₂, then choose the lift giving A₃ = −iA₁A₂.
The selected route pair carries the two-dimensional action. The
full calculation also retains the eight other routes. The price
operator preserves these sectors and commutes with the turns.

In direction j let Vⱼ deliver the input at x+eⱼ to x, including
the wrap. Write P± = (I±Aⱼ)/2. The unitary Tⱼ = P+Vⱼ + P−Vⱼ†
compares opposite directions in the two spin channels. Let S(T)
exchange inlet and tip with upper right block T and lower left
block T†. The [release](contacts.py) adds the electric and route
prices to

    Hcontacts = g Σⱼ [(I−S(I)) + (I−S(Tⱼ))],    g = π/4.

The unit local comparison on each axis has the same strength as
its directed partner. The [controls](test_guide.py) remove that
term, change its strength by 10% or route both spins in the same
direction. Each change fails the fit to the four moving probabilities.

Use detector phases exp(i(π+q)·x), adding π in every direction.
Relative to the mean sharp price C the diagonal blocks are dI and
−dI. The upper right block and the squared frequency are

    B = −g [(Σⱼ (1−cos qⱼ)) I − i Σⱼ Aⱼ sin qⱼ],
    W² = d² + g² K,
    K = (Σⱼ (1−cos qⱼ))² + Σⱼ sin² qⱼ.

The anticommutators cancel the mixed sine terms in BB†. The
centered generator squares to W²I. Each sign of W occurs twice
on the selected four inputs when W is positive. Write uⱼ = 1−cos qⱼ.
Then K = 2(Σuⱼ + Σᵢ<ⱼ uᵢuⱼ). Hence only zero pitch minimizes
the price of adding a lower. The same pitch minimizes the hole price.
For d positive the quadratic coefficient of W near zero is g²/(2d).
The inertia in chart units is d/g². Continuous pitch here describes
the imposed phase settings. The unexposed guide has only 64 pitches.

## Moving inputs and the stationary spin

At counts one and two, an inlet input transfers to the tip with

    p(t) = g² K [sin(tW)/W]².

Use (π/2,0,0) and (π/2,π/2,0), giving K = 2 and 6.
The ratio p(2)/(4p(1)) = cos² W permits two branches in (0,π).
This band contains both settings for the declared gains and biases.
The [reader](read.py) enumerates both choices for each input,
then checks the absolute transfer using decreasing sin(W)/W.
For the accepted frequencies x and y,

    d² = (3x²−y²)/2,    g² = (y²−x²)/4.

The rates determine only |d|. A tip and inlet price comparison
selects the orientation of the occupied preparation. The unexposed
rates on the ordinary guide are .80234211, .63073333, .87975757
and .42168454. They determine d between .041666662 and .041666671.

Compare the two orders of orthogonal signed turns on the guide with
the store routes untouched. Each occupied guide input contributes
−1. The filled reference therefore gives +1, the addition and the
hole each give −1. To test exchange, project each tip input onto
the upper pair at each pitch and normalize. The upper projector
has tip block (1+d/W)I/2. The projected spin inputs stay orthogonal.
Equal amplitudes over all pitches give a packet orthogonal to its
translation by two places. Occupy two such packets from the stores.
Translating by two interchanges them and leaves the filled determinant
unchanged since each occupied pitch occurs twice. The return against
idle is −1 for aligned spins and zero for opposite spins. These
[checks](occupied.py) test the prepared order sector and the finite
port chart. They give no continuous spatial symmetry theorem.

## A signed clock without the work reference

In two matched banks mix the rest tip and the tip at (π/2,0,0)
equally. Use the same spin in both. The banks differ by one rest
occupation before mixing. The two-mode detector reads the sum and
difference at relative phases 1 and i. Occupation of a detector
mode is the sum of its squared overlaps with the occupied inputs.
Subtracting the reference therefore cancels the common inputs,
including a common error in those inputs. The [recoil clock](recoil.py)
combines the four differences with weights 1, −1, i, −i. For an
extra lower this gives

    Cₜ = exp(idt) [cos(Wt) − i(d/W) sin(Wt)].

For a missing inlet input it gives the negative conjugate. Squaring
the central sample and subtracting the product of its neighbours gives

    Cₙ² − Cₙ₋₁ Cₙ₊₁ = exp(2ind) (1−d²/W²) sin² W.

The hole reverses the phase. Fit a common magnitude at delays
1, 4, 16, 64, 256 and 1024. Starting with |d| < π/2, intersect
the phase intervals in order. Refuse an unresolved magnitude,
a missing sample or multiple phase branches. The final delay alone
leaves aliases.

With per-probability error e the complex contrast error is at most
h = 4√2 e. The error disk for the product difference has radius
4h+2h² since true contrasts have magnitude at most one. For a disk
of radius r centered at z with |z| > r the angle error is bounded
by arcsin(r/|z|). At 100,000 trials per probability the simulated
signed intervals are [.041562, .041773] and [−.041770, −.041561],
rounded outward.

## A separate measurement of inertia

Apply a phase θ to all positive comparisons along one axis.
A four-step path against idle gives (1+sin(4θ))/2 on the selected
flag. Use 0 < θ < π/8. The neutral v4 receiver at one interval
gives sin² g with 0 < g < π/2. Matching that gain to the guide
is a hypothesis of the law. Neither a charged frequency nor a
stationary price enters the [current reader](inertia.py).

At rest, spin sign s along the axis gives B = −g(1−exp(isθ)).
The derivative of the contact with respect to θ divided by g
has upper right entry is exp(isθ), with the adjoint below.
This is the signed exchange current in the directed channel.
Differentiating its forward and reverse terms multiplies them by
opposite imaginary signs, as in the commutator with the receiving
load. The sign convention uses positive directed phase. The
analyser measures its two eigenports. Take their difference,
subtract the matching reference and average the two spin settings.
The tip input evolves into amplitudes cos(Wt)−i(d/W)sin(Wt) and
−iB†sin(Wt)/W up to common phase. The term odd in s cancels.
The missing inlet gives the same result because the two-port
current is traceless.

    J(t)/g = 2D sin²(Wt),     D = dg sin θ / W²,
    W² = d² + 2g²(1−cos θ).

Call the normalized readings at 16 and 32 intervals a and b. Then
D = 2a²/(4a−b). With x = 2(1−cos θ) and y = sin θ/D,

    y = d/g + x g/d.

Use θ = π/64 and π/32. The intercept divided by g is the inertia.
Multiplying by g gives the inferred energy. Require a positive
resolved slope and intercept whose product admits one. The
per-reading error after subtraction is bounded by 4e. Interval
arithmetic carries it through these ratios. The ideal inertia is
.06754746 on either charge and all three axes. The simulated
interval uses two million trials per probability on the first
axis. The observable measures response to a supplied phase in a
periodic guide. No free flight in physical length units is inferred.

## Withhold the spin response

Book a phase exp(ia(−1)ˣ) on Vᵧ with a equal to −π/8 times the
measured charge in units of three thirds. The path commutator
VₓVᵧVₓ†Vᵧ† reads exp(−2ia(−1)ˣ). The [survey](loop.py)
recovers a on |a| ≤ π/8 using four flag settings at every start.
On a tree, fixed per-edge phases telescope to endpoint differences
and give the identity around every cycle of comparisons. The
exposure is supplied on bookings. Its dependence on charge is an
input. It supplies no electromagnetic field equation.

After fitting the unexposed guide, multiply each input by the phase

    [exp(iπx/2) + i exp(−iπx/2)]/√2.

It has modulus one at each integer x. Use both spin signs s along z.
In the two pitches ±π/2 let X exchange them and Z distinguish them.
The pulse has eigenvalue +1 for Y = −iZX. The off-diagonal block is

    B = −g [(2−cos a) I − i(Aₓ Z + Aᵧ sin a X)].

The cross term in BB† is −2g² A_z Y sin a. For the pulsed tip
the transfer formula thus uses

    Kₛ = (2−cos a)² + (1−s sin a)²,
    W₋² − W₊² = 4g² sin a.

For a = π/8 the predicted inlet fractions at counts one and two
are (.96192509, .14310753) and (.68408458, .86102848). The
numerical propagation works in the patch basis. The
[occupied control](test_readings.py) also kicks the filled inputs
and subtracts their common contribution. Interchanging spin labels
or removing the direction dependence fails the prediction.
The forecast tolerances use the generator norm change bounded by
the offset error plus √Kₛ times the gain error. At time t a
projector probability changes by at most t times this norm
by integrating the perturbed evolution.

Both exposed frequencies lie in (0,π/2) for the stated settings.
With the path survey and unexposed speed fixed, sample two million
trials for each of the four probabilities on a single occupied
replica. The squared frequency difference divided by 2g² sin a
gives an interval containing two. This discrete response depends
on the specified spin-controlled paths. It is no laboratory
gyromagnetic measurement.

For each sampled family of M probabilities, use the union of
two-sided Hoeffding bounds at risk .01. With N independent trials
per setting the allowance is √(log(2M/.01)/(2N)) plus 10⁻¹⁰.
M is 288 for the two recoil signs, 35 for the current experiment
and four for the exposed replica.
