# What can two planes say about the electric field?

[Observers](README.md) · [Local comparisons](repeat.py) ·
[Flow calculation](electric.py) · [Dipole reader](clock.py) ·
[Tests](test_bulk.py) · [Scalar identities](Bulk.lean)

## Which address carries the field?

Reconstruct integers h,l,r by rounding in the measured basis

    (X,Y,Z) = h (√3,1,0)/2 + l (0,1,−1)/2 + r (0,1,1)/2.

Each terminal on the left has one distinct (h,l) address,
each on the right one (h,r). Their readings Y−Z and Y+Z
supply the second coordinates up to the common h/2. All
points round back within 10⁻⁸. A full star has eight
steps (0,a,b) with a,b in {−1,0,1} except the origin,
and eight (s,−sa,−sb) with s = ±1 and a,b in {0,1}.
Repeat these steps modulo an even period L ≥ 4. The
two-contact neutral arrival p = 1/4 gives p(1−p) on a
single change and p² on a double in the paired rule.

Keeping the electric charge solely on one planar address
has a cost. On that periodic triangular graph surround
the charge by squares of integer radius j from 1 through
⌊L/8⌋. With a uniform return the outward unit flow across
each cut exceeds one half for L ≥ 8. At most 48j edges
cross, since only 8j boundary sites can send and each
has degree six. Each step changes the radius by at most
one, so these edges are disjoint between cuts. With at
most M routes per edge the sum of squares is at least
Σⱼ 1/(192 M j) by Cauchy. It diverges with L. Equivalently
the potential at the source of the minimizing flow is
this total square sum by summation by parts. The conclusion
requires bounded conductance, unscreened unit charge and
a uniform return in one plane. A finite dipole can have
finite price in that same plane.

## What selects the capacity?

Give the field a separate address for each pair. The
two serial v4 exchanges of a lower 5 into vacancies
write 3,3 in thirds. The price is κ = 18/108 = 1/6.
Extend it quadratically to a continuous flow on each
route. A positive dual reverses all increments. Each
directed primitive move has parallel paths of the same
price. Write m for a single change, b for a double at
fixed h and d for a double changing h. These are three
classes of conductances. The hypothesis (3,1,1) uses
the neutral probability ratio with one path per double
change. This identification is a design choice.

Hold the centre at zero potential and apply a linear
voltage along a measured direction v at the ends. The
outgoing square sum is vᵀ M v with M = Σ paths · Δx Δxᵀ.
Both decoders give on all 933 complete stars

    M = diag(6d, m+2b+d, m+2b+d).

The discrepancy per entry is below 2 × 10⁻⁹ for (3,1,1)
and (1,1,1). Requiring the field to have the same isotropic
quadratic form up to scale as the neutral release gives
m + 2b = 5d. Equal double counts then imply m = 3b.
The one-path comparison gives 6,4,4. Allow distinct
double counts and (1,2,1) passes too. Multiplying every
count by two preserves isotropy and halves every
fixed-source price. The local form by itself fixes
neither the absolute calibration nor the extension.

## Can short dipoles resolve the ambiguity?

Write D for the graph Laplacian counting paths and G
for its inverse on zero-sum columns, zero on constants.
Unit injection at a with uniform return costs F = κ G₀₀.
Indeed the voltage is G times the injection. Subtract
the voltage drops from any admissible flow. The remainder
has zero divergence and is orthogonal to the drops.
Summing the squared drops once per edge gives G₀₀ by
translation symmetry. Moving the charge translates this
minimum. A supplied reversible operation does this on
the occupied columns. It stores no transverse radiation
or separate path record.

Pin opposite charges on the **same** register, with
ordinary propagation off. Their bill at separation u is
P(u) = 2κ (G₀₀−G₀ᵤ). The average over every relative
booking, including coincidence, is 2F. On the three
adjacent orbits write the bills S,B,H. Reflections
l ↦ −h−l and r ↦ −h−r separately, interchange and
inversion preserve the graph and act transitively
within each class. The source row of DG gives

    4m S + 4b B + 8d H = 2κ (1−L⁻³).

Use a [two-count transfer](CLOCK.md) on each pinned
pair. Even one path bounds its price above by κ through
the direct trial flow. Invert all three hit intervals.
Keeping b=d=1 gives a continuous interval for m. Freeing
all three positive integers, divide the right side by
each weighted lower price for an exhaustive upper bound.
Retain all triples whose interval sum contains the right
side with a 10⁻¹² rounding allowance. A failed bound or
several surviving triples cannot select one field. On the
two synthetic banks and both periods the sole survivor
recovers the specified count for each of the two laws.
Use those counts and κ alone to predict F. This extra
test depends on a common absolute work calibration.

With exact prices the entire positive real triple is
identifiable within this family. On zero-sum columns let
D(t) interpolate linearly between two choices and let
A be its derivative. The three derivatives of log det D
with respect to m,b,d are the sums over the corresponding
undirected edges of P(u)/κ, by differentiating the
determinant. The second derivative along the line is
−tr[(D⁻¹ᐟ² A D⁻¹ᐟ²)²]. It is strictly negative for
different triples since each edge class has separate
off-diagonal entries and A kills constants. Equal endpoint
gradients are impossible. The integer intervals above
make no precision claim for a continuous fit.

## How are the prices computed?

Use Fourier phases p,q,r on h,l,r respectively. At fixed
q,r in [−π,π] the symbol is A−B cos(p−(q+r)/2), where

    A = 4m + 4b + 8d − 2m(cos q + cos r) − 4b cos q cos r,
    B = 8d cos(q/2) cos(r/2).

The inverse at the origin mode is set to zero. For
q=2πi/L and r=2πj/L away from (0,0) put
Δ=√((A−B)(A+B)), ρ=B/(A+Δ), t=(−1)ⁱ⁺ʲρᴸ.
Summing the geometric cosine series of the reciprocal
over p retains just multiples of L, giving
C = (1+t)/((1−t)Δ). At (0,0) use (L²−1)/(48dL)
by summing csc²(πk/L) over nonzero k. The latter sum
is (L²−1)/3 by differentiating the logarithm of the
sine product for sin(Lx) twice and removing the pole.

Average C over q,r to get G₀₀. For a first step in l
or both l,r multiply by cos q or cos q cos r. For a
step in h use the reflection mean of cos p times
the inverse, (AC−1)/(8d) with 1 replaced by 1−1/L
at (0,0). This follows by shifting p by (q+r)/2
and averaging the two signs of each transverse phase.
Grounding one vertex and solving for every edge current
checks all four readings on small registers. The checks
include unequal b and d and an independent drive on
the outgoing flows.

## Does the isolated cost converge?

For (3,1,1) the primitive axes alone bound the symbol
below by 16j²/L² at maximum absolute frequency index j.
There are at most 24j²+2 entries per shell. Removing
a ball j ≤ εL therefore loses at most 26ε/16 in the
normalized inverse sum. Elsewhere ordinary Riemann
convergence applies. The same shell bound through L/2
gives F ≤ 13/96. Cauchy at the 24 exits gives
F ≥ (1−L⁻³)²/144. Both inequalities cover the one-path
control. The limiting integral for (3,1,1) reduces
after the p integral and symmetries to

    F∞/κ = ∫₀¹∫₀¹ 2/√(JK) dx dy,
    q = πx,  r = πxy,  J = (A−B)/x²,  K = A+B.

The removable value at x=0 follows by writing J as
a sum of c(πu)² ∫₀¹(1−s)cos(sπxu) ds for u =
1,y,1+y,1−y,(1+y)/2,(1−y)/2 with weights 6,6,2,2,4,4.
Here J ≥ 12 from 6(1−cos q) alone and K ≥ 8.
For either axis derivatives of order k from 1 to 4
divided by the respective lower bounds are bounded
in order by 40,180,940,5000. For K use 3(2π)ᵏ.
For J use Σcu² ≤ 24, Σc|2uu′| ≤ 36, Σc(u′)² = 12.
The x bound is 2π²(2π)ᵏ/((k+1)(k+2)).
For y replace (2π)ᵏ by πᵏ and add
2π²[1.5πᵏ⁻¹/(k+1) + πᵏ⁻²/2], omitting the last term
at k=1.

Writing these four bounds as a,b,c,d, the fourth
derivative of the integrand in either axis is at most
2(d+8ac+6b²+36a²b+24a⁴)/√96 < 2 × 10⁷ by the product
and chain rules. The two positive Simpson averages
give combined truncation at most 4 × 10⁷/(180 n⁴)
before multiplication by κ. The evaluation uses
degree 32 cosine and sinc series on [−π,π] and n=2048.
The next Taylor term is below 4 × 10⁻²². Allowing
10⁻¹⁰ in the integral for numerical arithmetic gives
F∞ in [.0092635116,.0092635159]. This rounding allowance
is an estimate. The finite network solves are independent
checks and the interval is numerical.
