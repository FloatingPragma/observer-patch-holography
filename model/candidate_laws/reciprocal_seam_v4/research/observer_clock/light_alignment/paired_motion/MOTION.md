# What predicts the recoil at later stops?

**A neutral packet and its response to a reversed
holding profile predict the signed charged displacement
within .84% in all directions at the three tested stops.**
A single scalar multiplying a stationary neutral moment
fails the same one-percent test. These are predictions
of calculated means on the [paired release](README.md).
The tests use different controls and keep the negative
results.

[Work](WORK.md) · [Local comparison](LOCAL.md) ·
[Clock choices](CLOCK.md) · [Running controls](REFERENCE.md) ·
[Displacement](charge.py) · [Propagation](clock.py)

## How do the work and position readers compare?

Let v be the positive stationary charge column,
E its bill and X a projected position score. Use
fresh copies to compare work with and without a
phase exp(iqX). The change equals

    2 Σ_links wᵢⱼ vᵢ vⱼ [1−cos(q(Xᵢ−Xⱼ))].

The curvature K along a direction uses the same
sum with the bracket replaced by (Xᵢ−Xⱼ)².
Equivalently measure vᵢ vⱼ from the position sum
and the odd transported probability (vᵢ−vⱼ)²/2
at that link. Keep both signs and the other positions.
The three by three K uses outer products. With
unit direction and step at most one the work gain
is between (1−q²/12)q²K/2 and q²K/2. The bounds
follow by the cosine expansion at pitch q = 1/8.
The [replay](experiment.py) derives K from the route
positions and applies the actual phases using optics.

| Terminal return, shared hold | Work forecast | Work gain | Signed displacement at one count |
| --- | ---: | ---: | ---: |
| (1,2,−2)/3 | .00137114–.00137294 | .00137216 | .02169494 |
| (2,1,2)/3 | .00128822–.00128991 | .00128912 | .02040531 |

For the signed reading take half the difference of the
two position means on opposite commands. Removing just
the second phase of the joint command gives work
.00063176 and reverses the signed Y change from
+.006823 to −.003544. The same routes and reversals
remain in the control. This comparison checks the
participation of the second reading.

## Where should neutral signals be compared?

The neutral comparison uses T on two upper marks.
The charges are zero, so its lowest column is uniform.
Let Aᵢ be the second displacement moment from neutral
calibration at position i. Its uniform average is the
neutral work curvature. On the shared terminal return
the charged position probabilities pᵢ = vᵢ² have
inverse participation 188.88 out of 11778. Compare a
second tensor A = Σ pᵢ Aᵢ at these same locations.
This uses charge positions from independent copies
and no charged work measurements. The two comparisons
are different. With Δ the displacement vector,

    A − K = Σ_links wᵢⱼ (vᵢ−vⱼ)² Δ Δᵀ.

This positive difference is the cost of variation in
the charging amplitudes. Replacing A by the uniform
reference need not preserve its sign. The [calculation](charge.py)
checks this identity across the two spatial decoders.

To compare K with a scalar s times a positive reference
A, take the extreme generalized eigenvalues l,h of
K relative to A. The least maximum relative error
over directions is (h−l)/(h+l) at s = (h+l)/2.
For several tests requiring the same s take the
extremes across all tests. The one-percent criterion
concerns shape at unknown scale. Equality with A
itself would require every eigenvalue to be one.

| Return, shared hold | Energy | Uniform error | Local error | Local error with equal weights |
| --- | ---: | ---: | ---: | ---: |
| Direct at 1597151118 | .260742 | 6.54% | 1.18% | 3.12% |
| Direct at 1597151106 | .250722 | 6.90% | 1.22% | 3.24% |
| One vote per terminal | .164171 | 3.89% | .645% | 1.11% |
| One per occurrence | .164003 | 3.86% | .640% | 1.05% |

At the terminal setting the local ratios are .978925,
.984380 and .991633. The first differs from one by
over two percent. At either adjusted return both
individual assignments also meet the shape test,
with local errors .52% to .67%. At the terminal
return their energies are .163900 and .158201.
Equal weights change the dynamics on the same links
and fail even on the two adjusted shared holds.

## Does the charge maintain that response?

For each t form the derivative of the signed position
change per count at zero pitch. With F = exp(−itH),
components X and Y and stationary input v, it is

    Cₜ(X,Y) = −2 Im ⟨Fv, X F(Yv)⟩ / t.

Subtract the initial means of X and Y. Use the symmetric
part for response along each direction. The code
evolves all four columns directly. For an exact line
this reduces to 2⟨Xv, sin(t(H−E)) Yv⟩/t on real
columns. The matrix norm error in that replacement
is at most 2R² ‖(H−E)v‖ with R the largest centred
radius, by integrating the residual through t.
It is below 10⁻⁸ in the tested shared releases.
At t tending to zero the line formula gives K
by expanding the link form and using Hv = Ev.
At finite t each spectral weight at positive
increment d acquires the factor sin(td)/(td).
This explains why the immediate work curvature
alone does not establish a velocity.

Keep both adjusted returns. Test whether E times the
response can equal the same scalar times A, as would
be required by a free reading with a speed tensor
proportional to A and the measured work as rest energy.
Fit the scale jointly through each listed stop.

| Through | Least error | Terminal joint derivative | Displacement / (pitch × counts) |
| --- | ---: | ---: | ---: |
| Work | .671% | .165107 | |
| 1 count | 1.107% | .163446 | .163243 |
| 2 counts | 2.863% | .158849 | .158635 |
| 8 counts | 20.713% | .117074 | .116724 |

Even allowing a separate multiplier at eight counts,
the terminal response differs from a scalar times
its own work tensor by at least 7.46%. This excludes
a simple relabelling of that elapsed duration as the
only explanation. It does not exclude other position
instruments or a position-dependent metric.

## What changes if the reference travels too?

On each neutral booking i send a reference and a
propagating amplitude. Compare their relative phase
at j using both signs of the quadrature. This requires
a calibrated reference branch and coherent delivery
to j. Write U = exp(−itT). Replace Aᵢ by

    Σⱼ Im(Uᵢⱼ) (Xᵢ−Xⱼ)(Yᵢ−Yⱼ) / t.

It tends to Aᵢ at short times. The propagation
[calculation](clock.py) applies U to a constant,
three positions and six products. Expanding the
two differences gives every required sum. A
[dense check](test_paired.py) uses the separate
amplitudes instead. This is a signed response.
Individual terms may have either sign. Check
positivity of the weighted mean at each stop.

Freeze the local scale from work and average these
rows with the detected pᵢ. At one, two and eight
counts the terminal errors are .673%, .743% and
3.486%. Even a refit through eight counts leaves
2.144% error. The corresponding uniform fit misses
by 8.709%. Surface geometry explains part of the
loss of response.

## Can independent electric readings predict the remainder?

Prepare the **neutral** comparison with amplitudes √pᵢ
and constant phase. This explicit choice is appropriate
for the positive input tested here. Keep its nonstationary
motion. Measure the same signed derivative with T alone
and with the reversed holding price max(U)−U, where U
now denotes the diagonal holding price in the [work
comparison](WORK.md). The reversed prices are nonnegative.
Compare the two readings B₀ and B₋. Predict the
charged response by 2B₀−B₋. This extrapolates the
linear term in the strength of the voltage profile.
Higher orders can falsify it. No fitted multiplier enters.

| Eight-count maximum error | Coherent neutral alone | With reverse-voltage prediction |
| --- | ---: | ---: |
| Direct at 1597151118 | 1.387% | .757% |
| Direct at 1597151106 | 1.494% | .832% |
| One vote per terminal | 1.131% | .401% |
| One per occurrence | 1.125% | .402% |

The error is the largest absolute departure from one
of the charged to predicted directional ratios.
The predicted forms are positive. At one and two
counts the prediction misses by less than .008%
and .032% respectively. These are numerical tests on
the nominal construction. Inferring the same precision
from sampled positions and signed transfers requires
propagating their own calibration and count errors.

A neutral control given the ordinary profile minus
its minimum reproduces every displacement exactly.
The two matrices differ by a scalar, which multiplies
all amplitudes at a stop by the same phase. The replay
checks this to 10⁻¹¹. The signed prediction tests how
the holding field changes motion. No such response
can determine the missing additive work price.
