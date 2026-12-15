# How much depth does one surface see?

**2a · Without the v4 exchange rate or a resolved line, L and R
each predict a lowest symmetric price between .29451 and .29460
radians per 256 local counts.** The short work comparisons also
constrain alternatives to a single normal path. In the independent
cosine family below, one hidden component supplies over 99.5% of
the unseen variance of the internal link on both sheets.

A [single frozen v4 matching](MATCHING.md) fails the local work
test for every sharp launch. The price belongs to the supplied
charged guide. The experiment leaves open the physical clock,
the electron identification and the realization of this guide
from v4 operations.

[Design](PLAN.md) · [Additional controls](CONTROL.md) ·
[Switch](source.py) · [Reader](reader.py) · [Comparisons](compare.py) ·
[Independent spectral sums](test_moments.py) · [Scalar identities](Work.lean)

## Which work records?

Use the [point switch](../points/README.md) at one address or
at two adjacent surface addresses, on fresh copies. Each observer
uses their own sheet and continuing records, including waits from
the matched release. The common unit, coherent supply, occupied
reference and store are supplied. Work here is in radians per
count unless the table specifies T = 256 counts.

Choose addition or removal with equal probability. Sign the store
loss by the change of lower number. On transfer the resulting
variable U samples the spectral measure of K at the offered seat,
broadened by the symmetric pointer. Indeed, addition samples the
empty projection and removal the occupied projection. Before
conditioning each has half its spectral weight. The projections
sum to the identity, so exactly half the offers transfer in
expectation for every input. Keep all other outcomes.

At order j, turn U into a sign with mean (U/2)ʲ by using a fresh
uniform threshold. For a cross term, choose a fair sign r and
offer (e + r exp(iα) f)/√2. Multiply the output sign by r.
After multiplying the conditional mean by 2ʲ, the sharp-pointer
answer is Re(exp(iα) ⟨e|Kʲ|f⟩). The diagonal terms cancel.
The range check bounds the spectral norm plus pointer width by
two. Each accepted or refused trial can withdraw at most four
from the neutral store.

The pointer has density cos²(πx/2) on [−1,1] scaled to half-width
10⁻⁵/T. The sampler includes the second and fourth moments.
Symmetry removes odd powers. Through degree five its correction
in normalized units is below 10⁻¹³ by the binomial expansion.
The reader allows 10⁻¹¹ for this and numerical errors. The test
compares local products with independent spectral sums on eleven
points per axis. The longest harmonic in a five-step return is ten.
The numerical allowance is a tested tolerance.

The sampler aggregates 2⁵⁶ synthetic offers per setting directly
from the three probabilities for refusal and the two signs.
It uses independent draws for the two banks. For n transfers
the margin on a sign mean is √(2 log(2 × 65536/.01)/n), conditional
on n. The refusal fraction has half that margin with the full
trial count. A union bound gives at least 99% joint coverage
for the simulated taps under ideal sampling. The pulse and line
replays retain their own uncertainties. The large counts describe
the resolution required of this experiment.

### Refusals can cost work

Let A and B be the empty and occupied weights of an input.
Let X and Y be the corresponding unnormalized positive and
absolute negative energy sums. A successful offer costs
(X+Y)/2 on average per attempt. On refusal an unchanged bank
costs zero. The other branch creates a particle and a hole
with probability AB for either supply, by the two projections
of the [reversible switch](../../packet/WORK.md). Its mean debit
per attempt is BX+AY. Thus, writing M = X+Y and D = X−Y,

    2(BX+AY) = M − (A−B)D.

For the average over the two arm signs, the mean square J gives
J/2 ≤ mean M ≤ √J. The mean absolute D is the larger of the
absolute fee and the absolute first cross term. For the extra
imaginary arm the real link also supplies an upper bound.
The replay bounds both contributions for every setting.
At the first seat the ordinary transfer debit lies between
.16404 and .40502 per attempt and the refusal debit between
.16386 and .40520. These are bounds from the source calculation.
Preparing the reference, operating the controller and resetting
the apparatus are separate costs.

## What can be inferred without a spectral line?

Use the [array](../README.md) with eight pairs. In left and right
internal banks the diagonal blocks of K are μI ± Σ vᵢ σᵢ sin kᵢ.
The upper right block is the real lower bidiagonal A acting
identically on both spin seats. Its diagonal is

    aⱼ + Σ uᵢ(1−cos kᵢ)²/2 = Mⱼ + δ,
    Mⱼ = aⱼ + 3 Σ uᵢ/4,
    δ = Σ uᵢ f(kᵢ),     f(k) = −cos k + cos(2k)/4.

The links below it are −bⱼ. The reader allows independent
values for all aⱼ, bⱼ, uᵢ, vᵢ and the stock fee μ.
The path, spin response and form of the harmonics are supplied.
No walk through order five wraps a period on this array.
Consequently local products take the constant Fourier term in
each variable, even with the shift between sheets.

The first cross terms at one address read Mⱼ and −bⱼ.
Moving the second seat one step on the surface gives −uᵢ/2
between the banks. Using the same bank, the positive axis spin
and phase π/2 gives vᵢ/2. The first diagonal reads μ.
Write V = 17 Σ uᵢ²/32, W = 3 Σ uᵢ³/16 and Y = Σ vᵢ²/2.
These are the mean square and cube of δ and the mean squared
kinetic term. The first seat has second moment μ²+M₀²+V+Y.

From left 0 to right 1 the shortest internal path takes three
steps. To right 2 it takes five. At these orders every step
must traverse the path. Averaging the products gives

    −b₀ (M₀M₁ + V),
     b₀b₁ (M₀M₁M₂ + (M₀+M₁+M₂)V + W).

Solve for V, Y and W. Removing the two surface contributions
gives the square and cube of u normal and the square of v normal.
Keep both signs of the normal speed. The additional tests use
the last left seat's second moment, the third between the first
pair and the fifth across the last three pairs. In the third
moment at the first pair the mixed average is
−Σ uᵢ vᵢ²/16, since the mean of f(k) sin² k is −1/16.

### Allow more hidden directions

This bound uses the two shortest paths alone after calibrating
the surface links. Allow any finite number of independent
hidden angles with the same f, a common additive correction on
every diagonal and no short wraps. Within-bank terms cannot
shorten these paths. Let S₂ and S₃ be the remaining sums of
squares and cubes after removing the two surface contributions.
Write p for the largest share uᵢ²/S₂ and t = |S₃|/S₂^(3/2).
Then t ≤ √p by bounding every |uᵢ| by the largest.
Concentrating the remaining squared strength in one component
also gives

    t ≤ p^(3/2) + (1−p)^(3/2).

The right side increases for p ≥ 1/2. Starting at the lower
bound on t², interval bisection gives p ≥ .99581 for L and
p ≥ .99667 for R. Two equally strong hidden corrections fail.
Small additional terms, a single internal angle and an equivalent
[encoding on the surface](../README.md#how-much-information-must-a-plane-carry)
remain possible. These comparisons alone give neither a period
nor a proper volume.

### Predict the lowest price in the one-normal family

Squaring K−μI gives the two link squares plus the scalar
kinetic square. At positive diagonal the inverse of A has
nonnegative entries. Each entry is a product of intervening
b values divided by the product of the traversed diagonals.
Its largest singular value increases weakly with every b and
decreases weakly with every diagonal, by testing nonnegative
vectors. Thus the least singular value of A has the opposite
monotonicity. With both surface u positive and an even normal
period, all minima occur together at zero surface pitch and
normal angle zero or π according to the sign of the normal u.
There the kinetic term vanishes. The reader checks positivity
and a fee smaller than the gap. It brackets both extreme
link squares by exact integer leading minors on a 10⁻¹⁴ grid,
widening for input rounding.

| Separate observations | L | R |
| --- | ---: | ---: |
| Symmetric price per T | .294518 to .294589 | .294519 to .294590 |
| Predicted addition at L or removal at R per T | .384500 to .384602 | .204505 to .204607 |
| [Reserved point window](../points/README.md) per T | .3845500 to .3845503 | .2045500 to .2045503 |
| Common rate allowed by all links and speeds | .78539808 to .78539826 | .78539805 to .78539828 |

The last comparison asks whether a single g is compatible with
4aⱼ, 2bⱼ, 4uᵢ and the speed magnitudes sin(g)/2 on [0,π/2].
Both intervals intersect the independent pulse measurements at
[1950](../points/CLOCK.md) and [D](../points/STAR.md).
The source used those relations by design. This checks recovery
and consistency of the transfer. Reusing the earlier line
records gives a cross-check on the same construction.

All three extra work moments agree on both sheets for every
case. Reducing the central b by a quarter raises the minimum
to .39153–.39163 per T. Reducing all links and even terms by
a quarter lowers it to .22085–.22098. Both changes and a 10%
slower normal speed fail the common rate test. Reversing the
normal speed survives because the odd sine terms average to zero
through these orders.

## Why measure the fifth power?

Take μ = 0 and v normal squared equal to three times u normal
squared. Reverse u normal and raise every a by 3|u normal|/2
to keep M fixed. At each surface pitch write the operator as
C + u f J + v sin(k) Z, where J exchanges the banks and Z
anticommutes with C and J. Both J and Z square to identity.
The square is C² + u f (CJ+JC) + sI with
s = u² f² + v² sin² k. Averaging drops odd sine terms.
Through the fourth power all terms odd in u contain either
f or fs. Both average to zero because the mean of f³ is 3/16
and that of f sin² k is −1/16. This holds as a full matrix
on either sheet.

The fifth cross term changes by 3b₀b₁u³/8. The positive case
has its minimum at zero with price .29451–.29460 per T.
The reversed case has its minimum at π with price
.0014368–.0014395, over 204 times smaller. Its zero-angle
price exceeds 39. The fifth reading separates these cases
on both banks.

## Replay

From the repository root run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.moments --raw
```

Omit `--raw` for the interval results without counters or debit
bounds. The [tests](test_moments.py) also vary the internal
links individually, change the fee and corrupt a held reading.
