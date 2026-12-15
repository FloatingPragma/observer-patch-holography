# Which readings distinguish a rest price from a launch cost?

Each trial fixes a [guide](GUIDE.md), local counters and a preparation.
Observers compare runs by the setting and trial identifier. Conditional
counts below use fresh successful preparations. The simulator samples
binomial or multinomial banks directly from the finite probabilities.
The trial numbers describe those simulated samples. They give no
estimate of the throughput of a physical apparatus.

## Two short guides forecast the larger one

Start with the B seats full and the bridges disconnected. At count j
set their common multiplier to the regularized beta integral
I(j/L,9,5). The [ramp](lane.py) sums the expectation of the generator
change at every switch. With L = 8192 on two and three receivers the
norm of the occupied columns projected into the positive subspace
is below 3 × 10⁻⁷. The 256-count preparation fails this test at
f = −1. This is a calculation of the preparation error. R accepts
by vacancy alone.

Let P be the prepared occupied projector, e the first home, and
Z = ‖(I−P)e‖². On success the extra column is y = (I−P)e/√Z.
This follows by expanding the exterior product with the offered
column. On refusal the column Pe/‖Pe‖ becomes e. For one-body
generator H the conditional admission work is y†Hy. The refusal
work weighted by its probability given the lower is
(1−Z)e†He − (Pe)†H(Pe). R's other repair output contributes
no offer. These changes exclude idle connector prices, which
cancel with their reserves. On four receivers at f = 0 the ramp
delivers 4.05433 phase units to the controller. An offer costs
1.24678 on acceptance and the weighted refusal contributes .36534.
The probabilities per repair are .5 for the wrong outlet, .10408
for an occupied home and .39592 for admission.

The receiving A uses a local arrival filter. On its two seats
compare one ordinary charged count U with an idle arm 72 times.
Detection at home after all bright outcomes has effect vv† with
v = [(I+U†)/2]⁷² e_home. It can be measured by comparing the
normalized local orbital with a vacancy and accepting with efficiency
‖v‖². On a double the orbital is occupied. Every other outcome
is a miss. The operator uses the bare one-link phase including
the idle field. The unwanted upper component has norm below
5 × 10⁻¹² at both settings.

On the stationary occupied reference the background is constant.
For the lower contact line the excess click rate is
|v† exp(−itH)y|². The two A modes seen by A₀ for N = 2 have
the same sign at launch and return. A₁ for N = 3 is a node of
mode 1, and sees opposite signs for modes 0 and 2. Hence the
two rates have forms C + D cos(at) and C′ − D′ cos(bt) with
positive contrasts. The [winding test](../native_pairs/frequency.py)
uses counts 0, 1, 2 and triples centred at 4 through 4¹² in
powers of four. It bounds half the angular difference from an
initial difference in (0,π), rejecting ambiguous turns. Here

    a² + 2am = 2g²,    b² + 2bm = 3g²,
    m = (2b²−3a²)/(6a−4b),    d = m(2g−m)/(g−m).

The [forecast](predict.py) fits both m and g without a supplied
field price. Each of 156 rates uses eight million successful
trials. For K simultaneous rates with n independent trials each
we use ε = √(log(2K/.01)/(2n)). Add 5 × 10⁻⁶ for preparation
and numerical error. Projection drift is bounded by the leakage
norm plus the measured orthogonality drift. Normalizing the
accepted column costs at most twice that error divided by the
smaller accepted norm, above √.75 here. Unitary propagation
preserves the vector error.

## Four receivers, with no arrival filter

For the forecast use the negative projector of the inferred H.
The hit probability per repair at seat i is

    [Z Pᵢᵢ + |(exp(−itH)(I−P)e)ᵢ|²]/2.

The miss probability is Z/2 minus that reading. The frozen
sensitivity check requires .01 < m < .05 and .78 < g < .79.
These are analysis bounds for these settings. The test stops
outside them. For half-widths u and v of g and m use
δ = 4.01u + 2.3v. The contact and bridge norms contribute at
most 4u before the field correction. The derivatives of d have
magnitudes m²/(g−m)² and 1+g²/(g−m)². Negative and positive
bands have separation above .02 across the two operators.
Projecting one negative subspace into the other positive one
gives a Sylvester equation with forcing at most δ. Integrating
the two decaying exponentials gives a bound δ/.02. The same
bound holds in reverse and thus for the difference of projectors.

Allow another 10⁻⁶ for the longer ramp. With projector error r,
the product Z Pᵢᵢ changes by at most 2r and the propagated
amplitude by at most r+tδ by unitary variation. Squaring the
amplitude costs at most twice this. Both hit and miss errors
are bounded by 2.5r + tδ plus 10⁻⁸ for arithmetic.

The [independent occupation replay](words.py) expands the 16,384
count ramp by minors into 3,003 words and compares with a sparse
lowest eigenvector. The discrepancy is below 10⁻⁶. It creates
the lower on each allowed word and evolves all 3,432 charged
words by the sparse stock generator. At counts 0, 2, 7, 23 and
71 the largest raw probability error is below 10⁻⁸. The
[scorer](validation.py) includes both refusals and samples two
million repairs at each seat and stop. All 140 comparisons pass
with K = 420 for the three reported rates.

Changing the release after the common preparation gives maximum
absolute changes above .10 for equal bridge signs across seats,
above .13 for unsigned interchanges and above .14 without flags.
Remove one unit of reserve from A₀ to X₀ after preparation.
Only the six-stock sector loses moves, so every accepted arrival
agrees. The two-receiver donor clock on the corresponding short
guide detects that change. Removing a unit from X₀ to B₀ instead
changes a four-receiver hit probability by more than .27.

## R keeps its own clock

Use full B contacts and empty A contacts without a ramp. R
splits the paid lower equally between storage and A₀. Call the
evolved words with and without the addition y and x. Recombine
the donor at four phases s = 1, −1, i, −i. For every word w
with the first home free the return probability contributes
|x(w)+s y(w+1)|²/4. Occupied x words contribute |x(w)|²/2
independently of s. Those are the double outcomes.

Subtract opposite settings. The real difference plus i times
the second difference equals the conjugate of the first-home
return amplitude. Indeed y is the exterior product of the
propagated first home with x. Removing at the first home and
taking the overlap with x keeps just the returning coefficient
because the propagated column is orthogonal to the background.
The [clock](return_clock.py) evolves both complete word spaces.

Add a random delay with the binomial distribution for 320 fair
choices. The mean complex signal at offset t weights a frequency
E by exp(i(t+160)E) cos(E/2)³²⁰. Except for the slow uniform
line all absolute frequencies lie between .72 and π on these
bookings, including the 1/16 surcharge control. Their weights
sum in magnitude to less than 10⁻⁹. Compare offsets 1 through
8⁷ in powers of eight with zero offset. Four million trials per
setting give K = 144 and an added 10⁻⁶ allowance. Each complex
reading has error radius 2√2 times the rate allowance. Bound
its angle by the arcsine of radius over observed modulus and
add both errors for the difference. Keep a unique winding within
the preceding interval starting at (−π/2,π/2).

A price of 1/16 on each lower in the guide raises the returned
price by 1/16. Every fixed-inventory arrival remains unchanged.
Charging the donor the same amount restores agreement. The clock
measures the cost relative to storage.

## A work reading without the kinetic fit

On two receivers filter the paid lower by the [ordinary contact](../native_pairs/visit.py)
and keep the first refusal of each attempt. Total success exceeds
.25 per repair. Move B aside by two signed rotations, split both
seats equally between A homes and tips on corresponding contacts,
then restore B. Equal amplitudes on A cancel both bridges on the
added column. The filtered energy spread is below 10⁻⁹. Reversing
one relative sign changes the excess B tip probability by over
.3 at count one although the initial mean work agrees.

The [work comparison](balance.py) measures the contributions
removed on switching to the common storage reference. Measure
each contribution separately on fresh copies. Compare the odd
single or marked word for 2g, the tip for ±d and the signed
symmetric and antisymmetric bridge outcomes for ±g with the
declared orientation. A neutral release calibrates g and a
[separate colour hold](../opposed_tips/prediction.py) calibrates
the squared-field unit. This infers the mean controllable work
under the stated energy accounting. The switching controller
and its conversion to physical work remain apparatus assumptions.

Subtract blank from loaded totals. Both calibrations use binomial
inversion with .01 family risk each. For the weighted sum let
sᵢ be the range of each signed component including its coefficient.
Use all four corners of the calibration rectangle and add
√(log(8/.01) Σsᵢ²/n) each way. This is the independent bounded
sum inequality with equal contributions from both trial banks
and four comparisons. Each bank uses 32 million trials per
instrument. The work bound has .01 family risk in addition to
the calibration risks. The [exchange test](SPIN.md) uses its own
counts. All confidence statements apply to their named families,
conditional on the preparation, clock and numerical allowances.
