# A moving profile has 71 visible cosines

**Three returns reject one repeated rotation. A fourth excludes adding an arbitrary constant to the rotation.** Counting the 71 distinct cosines uses the exact finite transfer. The four measured contrasts alone do not give that count.

[Calculation](return_clock_layers.py) · [Expected rates](return_clock_layers.json) · [Direct word replay](test_return_clock_layers.py)

## 2a · What the six holders compare

Use the [moving preparation](../row_26/layer_current.md) on the same Level 202 six-holder guide, for example entry 1235. Choose launch sign b and draw its fair branch. After n unobserved BA sweeps (2n continuing writes per holder), choose test sign a and draw its branch **independently**. Undo that test branch's three preparation turns in reverse order and compare the six recorded letters with its starting word. Each inverse takes three isolated turns since T⁴ = I. These nine booked turns are detector operations outside the free interval. Use fresh copies and keep all trials. Reusing the launch coin gives a different experiment, already changing the zero-sweep same-sign rate from 5/8 to 1.

Write ρ± for the two branch mixtures, d = ρ+ − ρ− and F = AB in matrix order. The success probability is tr(ρₐ Fⁿ ρᵦ F⁻ⁿ). Subtract the two opposite-sign rates from the sum of the two equal-sign rates to get C(n) = tr(d Fⁿ d F⁻ⁿ), with tr(d²) = 1.

| Sweeps | Each equal-sign rate | Each opposite-sign rate | C |
|---:|---:|---:|---:|
| 0 | 5/8 | 1/8 | 1 |
| 1 | 3/16 | 3/16 | 0 |
| 2 | 59/512 | 75/512 | −1/16 |
| 3 | 523/4096 | 123/4096 | 25/128 |

One repeated rotation predicts C₂ = 2C₁²−1 = −1. More generally Cₙ is a normalized positive mixture of cos(nφ) by pairing opposite eigenphase differences of F with weights |dᵢⱼ|² in its eigenbasis. By cos(2φ) = 2 cos²φ − 1 the second lag excess C₂ − (2C₁²−1) is twice the weighted variance of cos φ, here **15/16**. This applies the third-reading check from the Collider's early sky experiment on this guide's own return rates.

Even a constant plus any single harmonic at equal sweep intervals requires C₃−C₂+C₁−C₀ = 2 cos φ (C₂−C₁) by differencing. At absolute error .01 per probability, each contrast has error at most .04. The left magnitude stays above .58 and the right below .286. The equal steps here are named write counts. These comparisons do not exclude an independently calibrated change of elapsed time.

## 1 · Exact line count on the repeated guide

Represent a complex matrix by its action on real and imaginary coordinates. Set V = 8F and Z = 2d in this representation. Both are integer matrices. The symmetric map T(X) = VXVᵀ + VᵀXV has eigenvalues 128 cos φ. On the orbit of Z its distinct eigenvalues correspond exactly to positive return weights. The projections onto distinct eigenspaces are orthogonal and the coefficient matrix of consecutive powers is Vandermonde.

The first 71 flattened powers starting at Z are independent modulo 1,000,000,007. The next is their exact integer combination, solved on pivot columns and checked on all 1,600 entries. For the resulting monic polynomial p and a root x, apply the polynomial p(t)/((t−x)p′(x)) to T and take its normalized inner product on Z. This gives weight **1/120** at cosine −1 and **25/1512** at zero. The polynomial has no root at 128. Thus under indefinite identical sweeps the ordinary Cesàro mean of C vanishes while the mean of (−1)ⁿ C(n) tends to 1/120. Neither the resolution of all lines by finite data nor a unique physical energy or proper clock follows.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.return_clock_layers` from RER.
