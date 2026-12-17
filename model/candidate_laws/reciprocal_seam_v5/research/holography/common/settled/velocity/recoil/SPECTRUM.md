# Why every order gives the same frequencies

The homes of a line compare how often each sees the mark. On
the [balanced launches](PLAN.md) one complete list of services
leaves **the same standing frequencies and intensities for every
priority order**. The order can change the motion between homes
and the number of waits. Each contact counts once per list.
All frequencies here are relative to a parked copy of the mark.

## One moving charge

Number the homes from zero in order of increasing journal range.
Let q be the background charge minus the tag charge in thirds.
A mark at j changes the first j outward links from f to f+q
when launched at zero. Sum the conserved charge minus outward
flux to the left of each cut. This fixes the crossing of that
cut independently of the path. On a line the result determines
all internal fields.

For label 5 among 1s or 3s the contrast q is four. Setting
f = −2 makes every squared reading four. This is a relative
charge of −4 thirds even though the launched label carries
−3 thirds. For a neutral 4 among vacancies take f = q = 0.
On these sectors the electric phase is common to every
placement at every count. After removing that phase, a visit
with exchange angle g acts on neighbouring amplitudes by

    [ c  d ]      c = exp(−ig) cos g
    [ d  c ]      d = i exp(−ig) sin g.

All other amplitudes stay fixed. Here g = π/4. The variable
angle below computes a derivative at that setting. The release
itself always uses the registered angle.

## Reduction to a line swept from left to right

Expand disjoint visits in either order. Disjoint exchanges
commute. Moving the first visit to the end conjugates the list
by that visit. Mark each pair of neighbouring edges with the
sign of their order. Orders with the same signs differ only
by interchanges of disjoint visits. Indeed the first visit in
one can be moved to the front of the other past every preceding
disjoint visit, then repeat. A visit earlier than both neighbours
can thus move to the front and then to the end. This exchanges
two opposite adjacent signs. The inverse operation exchanges
them back. At an end either sign can be flipped in the same
way. Bring each unwanted sign to the end and flip it. This
connects all orders.

For an eigenvector of the list, total probability on either
side of any cut returns to its starting value. Only one visit
can change that total, so it leaves it unchanged. At that
visit both individual probabilities therefore stay fixed.
Conjugating by a first visit preserves each site's intensity.
This proves order independence of the spectrum and intensities.
The phases of the individual components may change.

## Frequencies and spatial calibration

Write ψ for the input to the sweep and λψ for its output,
λ = exp(−iΩ). Just before edge j let the amplitude at j be
bⱼ. Then b₀ = ψ₀ and

    λψⱼ = c bⱼ + d ψⱼ₊₁,      bⱼ₊₁ = d bⱼ + c ψⱼ₊₁.

At the end bₙ₋₁ = λψₙ₋₁. Elimination gives the recurrence

    d(ψⱼ₊₁ + λψⱼ₋₁) = (λ − exp(−2ig)) ψⱼ

with extrapolated ends ψ₋₁ = ψ₀/λ and ψₙ = λψₙ₋₁.
Put ψⱼ = exp(−ijΩ/2) xⱼ. Then xⱼ₊₁+xⱼ₋₁ = 2 cos(k) xⱼ,
where cos(k) = sin(g−Ω/2)/sin(g). For 0 < k < π the left
condition gives

    xⱼ / x₀ = [sin((j+1)k) − exp(iΩ/2) sin(jk)]/sin(k).

The right condition reduces to
(cos k − cos(Ω/2)) sin(nk) = 0. For m = 1 through n−1 set
k = mπ/n. Together with the uniform column m = 0 these give
n distinct phases for 0 < g < π/2,

    Ωₘ = 2g − 2 asin(sin(g) cos(k)).

At π/4 the lower half obeys Ω = asin(sin² k). Its partner at
n−m has phase π−Ω. Squaring the displayed x and summing over j
gives the normalized intensities for nonzero m,

    pₘ(j) = [1 + cos((2j+1)k)/r]/n,     r = √(1+sin² k).

Indeed the constant and cosine coefficients in the numerator
before normalization are 1−cos(Ω/2)cos k and cos(Ω/2)−cos k.
Their ratio is r. The uniform column has p₀(j) = 1/n. Thus
k counts standing half waves per journal interval including
the two half steps at the reflecting ends. The readout below
uses the intensity pattern to establish the mode number.

## What the exchange reader measures

Let O be the sum of the odd weights immediately before their
respective contacts in one list. The odd projector on an edge
is half the identity minus half its exchange. On an eigenmode
differentiate the unitary product and take its expectation in
the input eigenvector. The derivatives of the normalized
eigenvector cancel. Each gate contributes twice its transported
odd weight. At π/4,

    2Oₘ = ∂Ωₘ/∂g,       Oₘ = 1 − cos(k)/r.

The integrated exchange action is (π/2)Oₘ. The two independent
readers thus have different calibrations even after subtracting
the common electric price. The distinction comes from switching
contacts. An equality of the accumulated action and the phase
of the product would give the wrong prediction here.

## What difference the lowest frequency measures

For small k one obtains Ω = k² − k⁴/3 + 19k⁶/90 + O(k⁸).
In the convention Ω = k²/(2μ) to leading order, the long-wave
kinetic coefficient μ is 1/2 in units of Q services per squared
ruler step. P counts every wait as well. If a list takes b
P counts the coefficient on that clock is b/2. This limit is
a fact about the family of longer ideal lines. The two finite
openings have the [measured coefficients](README.md).

A common phase per count on every placement also acts on the
parked branch and drops out of all these comparisons. In
particular, assigning a constant to the conserved number of
negative marks would shift every arm by the same phase.
A rest frequency needs another comparison that fixes this
offset, or a separately established physical law relating
kinetic and rest readings. The fixed-inventory experiment alone
leaves that offset free.
