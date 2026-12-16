# Reading a mass scale from all 32 surface seats

**2a · L and R separately recover the period 124 and a
twofold light response.** With no selection on energy, both
infer a positive rest price near .29455 radians per 256 local
counts. Neither receiver uses a charged eigenvalue, a colour
speed or the other receiver's result in the fit.

[Design](PLAN.md) · [Detector](source.py) · [Inference](read.py) ·
[Checks](test_winding.py) · [Scalar identities in Lean](Winding.lean)

## What changes at the surface?

Use the supplied [two sheets](../README.md) with a cut dial
at θ = 2πj/128. Set the surface pitch to zero. At each bank
choose a seat uniformly among 32. Offer to add a lower or
remove one with equal probabilities. The supply is one
zero-price port and the [paid switch](../../packet/POINTER.md)
translates the absolute store. Use its compact pointer of
half width 10⁻⁵ radians per T = 256 continuing counts.

Record delivery or refusal. On a delivered event use the store
loss with positive sign on addition and negative sign on removal.
Call this reading u. For w = −1/8, 0, 1/8 record a binary tap
with mean log|u−w| / log 256. The full support must lie in
1/256 ≤ |u−w| ≤ 256. The detector declines the entire setting
on overlap with a limit. It also checks the common spectral
gap in the declared construction. The fit is conditional on
this gap. A paid price can differ from a [sweep angle](../../../../../openwave/row_23/action_gaps.md).

Averaging a seat projector gives I/32. The two signs resolve
complementary spectral projectors. Thus delivery has probability
1/2. With the pointer width set to zero the conditional mean
multiplied by log 256 is

    L(θ,w) = Σ_p log|det(H(p) + (μ−w)I)| / (32 D),
    Dp = θ + k·shift + 2πj,        0 ≤ j < D.

Here k is the surface pitch, H the paid generator in radians
per T without the common stock fee μ. The calculation uses
every positive and negative line, including their multiplicities.
The apparatus never tells the reader which line transferred.

### Where does the work go on refusal?

For a chosen seat write a, b for its positive and negative
weights, u, v for their unconditioned contributions weighted
by absolute energy. The neutral work per attempt is bu+av.
The identity 2(bu+av) = u+v−(a−b)(u−v) holds for a+b=1.
The difference u−v is the seat diagonal of H. Its only possible
term is proportional to sin p, which averages to zero on this
sheet, including the two-sheet taps at 1 < h < D−1. Averaging
over input signs and seats cancels the stock fee. The signed
and neutral contributions to mean work are therefore equal.
Each is measured on its own copies against a uniform threshold
in [−1,511], entering zero for the other branch. This covers
switch work. Preparing the stock, choosing the cut and resetting
the apparatus have separate costs.

## Which length do the observers measure?

Fix k and w. Factor the determinant as a Laurent polynomial
in exp(ip). Every inside root z contributes −zⁿ/n to the nth
complex coefficient of the logarithm on the circle, after
pairing reciprocal roots and summing a conjugation-invariant
set. The expansion follows from log(1−z) = −Σ zⁿ/n.
Averaging the normal pitches keeps only n divisible by D.
For the [isolated positive root](BOUNDS.md) exp(−κ) of
multiplicity g, the lth nonconstant coefficient is therefore

    C_l = −g exp(−lDκ + il k·shift)/(32 l D)

within the stated error. For k=0 write a = −C₁ and b = −C₂.
Then g/D = 16a²/b. Require exactly one integer pair with
D even from 116 through 136 and 1 ≤ g ≤ 64. Both banks
recover g=2. This is multiplicity within the single dominant
root hypothesis. Several unresolved rates or an unknown seat
gain need a different inference. The count alone gives no
spatial spin assignment.

For each w intersect the attenuation estimates from the first
two coefficients. Write Y = T² sinh²κ. At zero surface pitch
the [pole equation](BOUNDS.md) gives, within the link allowance,

    v² Y(w) = m² − (w−μ)².

For s = 1/8 set n = Y(−s), z = Y(0), p = Y(s). Then

    v² = 2s²/(2z−n−p),    μ = v²(p−n)/(4s),    m² = v² z+μ².

This jointly calibrates the normal speed v per count and
positive price m. The dimensionless reduced Compton length
Tv/m in normal steps follows from the quadratic dispersion
on this guide.

| Independent inference | L | R |
| --- | ---: | ---: |
| Normal speed | .35143 to .35590 | .35135 to .35582 |
| Fee per added lower | .08856 to .09156 | .08851 to .09152 |
| Positive rest price | .29232 to .29697 | .29225 to .29691 |
| Reduced Compton length | 302.9 to 311.7 | 302.9 to 311.7 |

### Reserved comparisons

* All three third harmonics agree on each bank. At w = s/2
  the first harmonic agrees with Y = (−n+6z+3p)/8. The
  [stationary switch](../store.py) agrees with m+μ at L
  and m−μ at R.
* For k along x or y in steps q = π/(4T), the first phase
  gives the two shifts (51, −34). Equal spatial coefficients
  predict Y(k,0)−Y(0,0) = T² sin²q. Both axes pass.
* Interfere the two injection sheets with factors
  1+Re(c exp(iph)), c = ±1, ±i. Taking the two signed
  differences divided by two recovers the response weighted
  by exp(iph). Its second winding at w=k=0 uses length
  2D−h instead of 2D, including the denominator. Only h=47
  fits. The opposite winding predicts the unused length
  2D+h. Both banks pass. The independent [colour survey](../reader.py)
  confirms all four integers and the normal speed.

### Can slow motion imitate a different mass?

Reducing only the normal term by a tenth gives speeds between
.3163 and .3201. Both banks keep a rest price consistent with
.29455. The colour speed and both surface tests fail. The
measured squared speed ratios on the two axes include 1/.9².
Reversing the normal spin coupling preserves every energy and
escapes this detector. The [standing currents](../current/README.md)
distinguish that change.

Three quarters of the internal coupling and the opposite
fee give .2197 to .2221. Changing only the array to 132,
(−57, 33) and 92 recovers those integers and the original
price. The spatial and work units belong to the comparison
law. The [physical clock exclusion](../../../SCALE.md) still
applies. There is no physical electron mass in these counts.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.winding
python -B -m "$p" --raw
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
