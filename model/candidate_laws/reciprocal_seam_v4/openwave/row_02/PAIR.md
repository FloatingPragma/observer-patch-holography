# How much does separating two unit charges cost?

**On four Level 1 paths the observers separate a field cost of .083330
to .083337 radians per intervening link from a local pair difference
of .002204 to .002214 radians in one count.** Moving one compensating
colour at each end changes the local difference by almost a factor of
nine. On the shortest path, a separate measurement confirms a charge
oscillation that is independent of that symmetric change. The two
measurements distinguish a preparation price from a motion of the charges.

[Wiring](apparatus.py) · [Phase experiment](pair.py) · [Signs](pair.json) · [Return clock](oscillation.py) · [Charge counts](oscillation.json) · [Local checks](test_pair.py) · [Sweep checks](test_oscillation.py)

## One experiment, two neutral ends

Use [the deposited contacts](../../source.py) of release
`20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The paths in order are 7–6–20–78, 4–7–6–20–78, 0–4–8–11–10–36 and
0–4–8–11–10–36–74. Enrol each separately on fresh replicas.
Each owner counts continuing records after release, including waits.
Every path has both end pairs active on the first count. Each link
between the pairs pays its electric price, including idle links.

Hold three positive colours outside each end. Route k to the outer holder
and 3−k to the inner holder, one third per colour. The [wiring](apparatus.py)
specifies the four exterior chains per path. Use their occupied prefixes
in colour order. Other exterior links read zero. Every transfer changes
the two reports on the same link with opposite signs. The calculation
checks the charge balance of every word. The exterior is common to the
alternatives within a trial. The trial supplies the preparations and
terminal comparisons. No new settlement is assumed.

Put two negative lowers on the path and leave all other slots vacant.
At each end include the three fixed colours in the charge report. A
single lower makes that end neutral. Two lowers make it negative by
one unit. No lower makes it positive by one unit. This identifies a
negative excess and a positive deficit relative to a chosen neutral
reference. Assigning particle and antiparticle names would require
further evidence.

## Separate the field from the local comparison

Orient each end edge inward. Its electric reading in thirds is k−3 with
an outer lower and k otherwise. Write χ = 1/108, g = π/4, a = χ(k−3)²,
b = χk², d = (b−a)/2 and w = √(g²+d²). On an end with one lower the
registered first comparison has diagonal a+g, b+g and off-diagonal −g.
Its lower price is (a+b)/2 + g − w, with outer probability (1+d/w)/2
and positive real amplitudes. Call the product of those two lower
modes N. This is a supplied preparation. Compare it with P, both lowers
at the left end. P pays a on the left and b on the right, with no
exchange cost at either end. Every intervening link changes from 0 to
−3. Any active internal relay pair has two vacancies. Thus the price
difference on a path with j intervening links is

    Dⱼ = j s + Hₖ,       s = 9χ,       Hₖ = 2(w−g).

An independent check reconstructs the prices from the end odd-port
probabilities and all the electric readings. The phase experiment
uses neither price as a decoder input.

Launch (N + z P)/√2 for z = 1 and i. After one count bring the right
inner slot across the vacant relays by full exchanges with their electric
writes. Require the left outside occupied, the right outside and every
remaining relay vacant. Compare the symmetric and antisymmetric signs on
the two adjacent inner slots. Give failures score zero. The surviving N
word has amplitude c = g/(2w) before the launch normalization and the P
word has amplitude one. Both end modes acquire only their respective
phases. The two unconditional sign means form c exp(i Dⱼ). The argument
uses the positive-real half plane on the stated price branch. All four
registered Dⱼ are below .34. A copy of the launch choice between N and P
kills both contrasts.

For k = 0 the first two paths give s = D₂−D₁ and H₀ = 2D₁−D₂.
Since |d| = s/2, infer g = (s²/H₀−H₀)/4. The simulated signs give
.78373–.78710. These two observations predict the fourteen unused
combinations of paths and colour settings, including
H₁ = H₂ in .0002450–.0002462. Removing the field price gives zero
phase within uncertainty. Halving g with the original preparation
changes all four k = 0 contrasts beyond the registered forecast.

The gap measures a change in end exchange and electric work. In particular
it vanishes for equal end prices. A term proportional to the number of
lowers contributes equally to P and N. Even a perfect inference of Hₖ
cannot assign a separate price to one free lower.

## What happens when the middle opens?

On 7–6–20–78 the priorities are 17, 28, 23. The two end visits are followed
by the middle visit. In a sharp separated launch either orientation loses
its separation at count two with probability

    (g sin W / W)²,       W = √(g² + (s/2)²).

Only the middle field changes during that visit. The two orientations
lead to distinct neutral words, so this loss holds for every coherent
combination of them. The phase inference predicts .49633–.50309.
Four fresh counts give .499697 to .499699. The bound uses the operator
norm of the change in the traceless two-site generator, at most
|Δg| + |Δs|/2. Integration of the unitary difference bounds the
probability error by twice this quantity.

There is an exact two-dimensional comparison through both visits.
Write 1 for a lower, 0 for a vacancy. Prepare

    C = (1100 − 0011)/√2,       R = (1010 − 0101)/√2.

The middle swap interchanges C and R. Each of these four words has one
outer lower, so its two end links pay a+b. In R the end hops to 1001
and 0110 cancel separately. The end exchanges give 2g on R and zero
on C. Removing the common a+b per count leaves, in order C,R,

    ends    diag(s, 2g)
    middle  [[s+g, −g], [−g, g]].

This proves invariance for every symmetric k. With d₀ = s/2, half
the trace of the sweep after removing the determinant phase gives

    cos θ = cos(W) cos(d₀−g) − (d₀/W) sin(W) sin(d₀−g).

The determinant-one matrix satisfies its quadratic characteristic
equation. Its off-diagonal element at sweep n is the one-sweep
element times sin(nθ)/sin θ. Starting in C, the probability of one
lower per end is therefore pₙ = V sin²(nθ), with V = p₁/sin² θ.
The first two probabilities give cos² θ = p₂/(4p₁). The folded beat
is **1.988315–1.988319 radians per sweep**. Taking g from a neutral
upper control with p₁ = sin² g on the registered branch and s from
fresh separation measurements independently predicts 1.98830–1.98833.
This neutral calibration uses two uppers on an otherwise empty four-site
path with zero exterior flux and no compensating colours. It keeps the
contact order. The charged preparations use the declared exchange and
electric coefficients when preparing the end modes. The held comparisons
test predictions conditional on that preparation.
The predicted trace uncertainty is at most twice the sum of the errors
on g and d₀ by the unitary difference bound for the two traceless factors.

The measured visibility gives at least .28893 probability of opposite
end charges at every complete sweep in this construction. Each direction
has equal probability. It gives no fixed location for the negative end.
At sweep three the one-per-end prediction is .01785–.01786. Marking
the original orientation gives .39658. The even combination gives
.77530. Changing the colour split at one end only gives .11311.
The other held stops are 5, 11, 37 and 89 sweeps. The beat belongs to
a pair that exchanges with two neutral ends.

## Resolution

Each sign or occupancy mean uses 2⁴⁶ simulated launches. Keep all
three bins for each sign, including rejection. The separate loss
comparison keeps both outcomes. Across both experiments at most 128
means enter the checks. For each allow √(2 log(256/.01)/2⁴⁶) + 10⁻¹⁰.
This gives simultaneous counting coverage of at least 99% by Hoeffding
and a union bound, including a margin for rounding the sampling
probabilities. The deposited controls remain fixed. On different numerical
libraries a seeded multinomial draw moved one event between two bins.
Replay allows one such reassignment across the entire simulated control
bank, retaining exact integer totals and exact observation and loss bins.
Its effect on any sign mean is at most 2/2⁴⁶. The angular error is bounded by the arcsine of the joint
radius divided by the observed modulus. Unresolved contrasts fail.
The forecast propagates both endpoints, using that sin² is 1-Lipschitz.
The bounds assume the calibrated phases and exact preparation model.
