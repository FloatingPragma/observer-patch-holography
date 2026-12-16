# A gain comparison with two stops on the same rail

**2a · Prediction.** At Q, using the second electric write as a common
input to square and fourth-power detectors predicts a ratio of **.670**
between two preparations. Using the increment from write two to three
predicts **.476**. Both survive unknown constant gains. The recorded
inputs are stopped electric products. The two detectors on that same
input are a proposed independent check.

Use [the eleven homes and taps P,Q](rail_match.md) in Level 202 r3000,
release `20261203-electric-seams-v1`. The [extract](rail_gain.json)
pins the manifest, signals and `rail_products.json` (SHA-256
`400fbd971222fbf9590679d6e244e4067a37d68bfb78018dffe97f34edb5d7ef`).
Start one positive at G with zero guide flux and fixed exterior. Let it
run unobserved for one or five returns of the five-write material cycle.
On each stopped trial hold the resulting sharp charge, start the field
comparison with zero magnetic difference and take both readings relative
to G. Use all attempts, with separate simulated samples of 2²⁶ per tap
and stop, seed 202612161545. These are the per-tap sums, distinct from
the shared sample across taps. Neither clock supplies a proper duration.

## What to compare

Set X = 162 E₂, Y = 1458 E₃. Fix V = X or Y − 9X before comparing
detectors. Suppose that conditional on the stopped result, one real
Gaussian field reading at this aperture has displacement λV, unchanged
blank variance s² and no further random displacement. Use the displayed surface coefficients as a supplied normalization
on the **same filtered leg**. The final ratio is unchanged by any fixed
nonzero choice of the two coefficients. With field reading f, the two scores are

    A = √2 (f² − s²)
    B = ±(4π/√3) (f⁴ − 6s²f² + 3s⁴).

Gaussian averaging first on each displacement leaves just its second
and fourth powers. Then average over the whole stopped mixture. Thus

    χ = |mean B| / (mean A)² = (2π/√3) R,    R = mean V⁴ / (mean V²)².

Unknown fixed output gains multiply χ by one common factor. Calibrate
χ at stop one and predict χ at stop five using the last column below.
The independently observed χ values are still needed.

| Tap | V | R₁ | R₅ | χ₅ / χ₁ with sampling bounds |
|---|---|---:|---:|---:|
| P | X | 2.73987 | 1.46071 | .53313 [.53030, .53598] |
| P | Y − 9X | 3.07038 | 1.60821 | .52378 [.52032, .52727] |
| Q | X | 4.00057 | 2.67914 | .66969 [.66393, .67550] |
| Q | Y − 9X | 3.66476 | 1.74579 | .47637 [.47321, .47956] |

Only G,A,B are reachable on the first return. At Q, X is 0,0,19 there,
so R₁ = 1/Pr(B). Two charged transfers give Pr(B) = [(π/4) sin(w)/w]⁴
with w² = (π/4)² + (1/216)², hence R₁ = 4.00005965. The
[replay](rail_gain.py) checks both powers on both stops against native
evolution and the reverse-pilot forecast. Divide V by its maximum
absolute value on the stated support (all eleven on later returns).
The two even powers then lie in [0,1]. With independent trials, Hoeffding
and a union bound over both taps, two filters, two powers and ten
nonzero stops give failure ≤ 160 exp(−2·2²⁶·.00031²) < .00041 for
absolute moment errors .00031. Divide interval endpoints outwards.
This covers sampling under the simulator model only.

Taking powers of one mean displacement instead predicts a ratio of one
when defined. A single real displacement cannot reverse B across stops.
Signed sums across patches or filtering *after* taking powers are different
instruments. The blank variance, aperture and transfer of the field
calibration to these trials are supplied. Rescaling λ by r and the output
gains by r⁻² and r⁻⁴ preserves the means.

## 2b · A restriction on the interpretation of the recovered positions

Suppose the seven main homes GABCDEH are assigned Fourier phases 2πj/7
and zero normal coordinate. At either tap every square of an affine
filter of X,Y lies in the span of 1,X,Y,X²,XY,Y². Its rank on these
homes is six. The three cosine and sine pairs plus one have rank seven.
Indeed the unit vector orthogonal to the six columns is orthogonal to
one, so its projections on the six trigonometric targets have squared
sum 7/2 by discrete Fourier orthogonality. Some unscaled entry must
miss by at least 1/√12. This allows different coefficients per target.

Also the first five noncentral homes have distinct projective directions
[X:Y] even allowing half a display bin in the raw millionths. A homogeneous
quartic vanishing there must be zero. No sum of fourth powers of linear
filters **without offsets** at one tap can vanish on the main rail and
be nonzero on a branch, as a pure normal mode would require.

The [exact rank checks](test_rail_gain.py) retain the positive controls.
At one tap all monomials through fourth degree together have rank eleven.
With both taps on the same mixture, one plus their ten separate linear
and quadratic columns have determinant 47999264005993130156096. Either
permits exact interpolation. Choosing an invertible mode table and
inverting it again leaves any rescaling of its normal columns invisible.
An independent ordered blank and held drive on the matched aperture
would test the relative normalization.
