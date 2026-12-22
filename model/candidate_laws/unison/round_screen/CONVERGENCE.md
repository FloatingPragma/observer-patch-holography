# What the centered Arc readings approach

**2a · Fixed angular bands.** Home 0 and the last home can compare the
same [delivered records](receive.py) after settlement. In the ideal
[Arc instrument](law.py) with unit gap and s = h = 1/3, the construction
below consistently estimates the ordered quiet covariance of any fixed
finite set of whole angular bands and rescaled time lags, including degree
zero. It uses only active writes. The canonical instrument, full enrollment,
[round metric](SURFACE.md), pin and count conversion are inputs. This is a
growing-level result, distinct from the [finite experiment](PLAN.md).

## Which covariance

Stack the weighted edge difference and the local pin vertically in B. The
edge rows take differences of x divided by square root of corner area and
multiply by square root of edge weight. The pin rows are mI, m = c/(2R),
c = √(3/2). Then K = BᵀB is exactly the pinned operator in the surface proof.
For opening position reports stack the mean of lo and hi with the first pin
reports. For closing reports stack close with the last pin reports. The
middle reports are rates. The recorded drive in the first kick is the
transpose of the edge rows applied to the load gains, plus the pulse column.

These are the [same three Gaussian strokes](../FIELD.md#one-pass-and-one-clock)
with enlarged B. The split contrast is independent of the mean pointer and
recoil. The extra pin reports never influence load choices or the stop.
Conditioning on the entire load path therefore preserves the noise laws.
For a real unit eigenvector V with eigenvalue k, project positions on BV/√k
and rates on V. The weighted common vector is proportional to the square
root of corner area. For it k = m² and the position projection uses only
the pins. Distinct orthonormal modes have independent centered noises.

At each block start compute the [conditional mean](../FIELD.md#conditional-and-averaged-readings)
from all preceding reports, starting with the thermal covariance 3I/2.
Within that block subtract the propagated mean including the recorded
drives, **without updating on any pointer in the block**. Resume the full
filter for the next start. The residual block has covariance

    M Gᵦ Mᵀ + D Λ Dᵀ.

Here Gᵦ is the conditional covariance after b passes, M propagates initial
quadratures to the chosen noiseless readings and D propagates all fresh
noise inputs of diagonal covariance Λ, including imprecision and recoil.
The conditional Gaussian law is independent of preceding pointer values.
Thus disjoint residual blocks are independent given the load path.

## Loss of the thermal preparation

Set θ = 2 asin(h√k/2), ω = √(k(1−h²k/4)) and S = diag(√ω,1/√ω).
In S units the homogeneous pass rotates by θ with first row (cos θ, sin θ).
For fixed ℓ, [the surface result](SURFACE.md#fixed-eigenvalues-on-the-unit-sphere)
gives √k, ω of order 1/R and Rθ/(ch) → ℓ+1/2.

The [Gaussian kernel recursion](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/MIXED.md#how-the-initial-uncertainty-is-lost)
applies mode by mode because each position half-step adds kZ/2 to the
quadratic kernel A and the middle step sends U to (U⁻¹+Z)⁻¹, where
Z = diag(s+ih,s−ih). Put W = √(k(I+kZ²/4)) with positive real part.
The initial thermal kernel is fixed positive definite. The recursion gives

    ‖(Aᵦ−W)(Aᵦ+W)⁻¹‖ ≤ C exp[−4b asinh(s√k/2)].

At fixed s the needed second estimate is **low frequency**.
W/ω = I + O(k) by expansion at k = 0. Thus Aᵦ/ω → I and the kernel
covariance formulas give S Gᵦ Sᵀ → I/2 uniformly for b ≥ b₀ if b₀/R → ∞.
No bound tending to zero for all high modes follows.

## Recoil and estimation on one stopped history

Write U for the pair of centered opening and middle projections multiplied
respectively by √(ω/k) and 1/√ω. In those units the imprecision covariance
is diag(ω/(sk), 1/(2sω)). The middle reading includes an O(1/R) shear of
the opening quadratures and the first kick recoil. Each half-kick adds
variance sk/(4ω) to scaled momentum, and the drift adds ωs/2 to scaled
position. Both are of order 1/R. Whole passes rotate and the partial shears
stay bounded. Over order R passes the accumulated recoil has order-one
variance. In particular each complete pass contributes order 1/R to the
trace, preserved by subsequent rotations. A late variance or general pair
of late readings needs the full corresponding D Λ Dᵀ subtraction.

There is a simpler comparison using the beginning of each block. For each
fixed τ ≥ 0 take r nearest to τR/(ch). Average U over w = ⌈R/log R⌉
successive passes at the start and again starting r passes later. Form
late times early transpose, subtracting the known imprecision covariance
times the number of overlapping samples divided by w². Call the mean over
blocks Cᵣ. Use this also at r = 0.

The homogeneous rows change by O(w/R) in a window. Only recoils in the
first window can correlate the two averages. Each such noise enters both
with bounded propagation coefficients and contributes O(1/R), giving
O(w/R) total bias. Thus E Cᵣ tends to half the rotation through (ℓ+1/2)τ.
Each average has variance O(1+R/w) from the bounded input and recoil
variances and the independent imprecisions. Gaussian fourth moments bound
the standard error of every product mean by O(log R/√J) for J blocks.

For N homes take H = ⌊N^(3/4)⌋. The [load survival proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/SURVIVAL.md)
applies unchanged to the independent (1,5,1)/7 opening, fresh fair split
signs, complete passes and original stop. With probability tending to one
the first H passes exist. Use the second half for disjoint blocks of length
max r + w + ⌈R⌉. Then b₀/R and J are of order √R and the standard error
vanishes. Retain an explicit shortage outcome otherwise.

Since C₀ → I/2, the measured gain Cᵣ C₀⁻¹ consistently identifies the
rotation. The canonical commutator gives the ordered late–early position
covariance in S units as the limit of

    (Cᵣ)₁₁ − (i/2)(Cᵣ C₀⁻¹)₁₂ → exp[−i(ℓ+1/2)τ]/2.

This imaginary part uses the supplied action unit and the measured
retarded response. Negative lags follow by conjugation.

## Relation to the finite power estimates

[The finite reader](bands.py) uses [generalized least squares](../covariance.py).
In one mode let L take the normalized opening quadratures to the unscaled
residual reports, Q = D Λ Dᵀ and W = (LᵀQ⁻¹L)⁻¹LᵀQ⁻¹. For residual vector y,

    E[ |Wy|² − tr(WQWᵀ) ] = tr(S Gᵦ Sᵀ).

This identity holds at the actual width 16 and every available prefix.
The full M and D include each intervening kick, drift and imprecision.
In particular subtracting only the diagonal imprecision would generally
give a different answer. The reader adds one to the estimated trace for
the ordered positive-frequency coefficient, using [x,p] = i in action
units one. This additive term is supplied.

For a consistent variant use the same estimator with width ⌈R⌉ in the
second half of H. Per pass the opening and middle rows of L form a rotation
followed by a bounded invertible shear and scalings √(k/ω), √ω. Both
scalings are of order 1/√R. Thus LᵀL has upper and lower bounds by positive
constants. Q dominates the independent imprecision diagonal. It also has
bounded norm because each whitened recoil input reaches each later report
with coefficient O(1/R), giving a bounded Frobenius norm for the recoil
matrix over ⌈R⌉ passes. Hence WQWᵀ is bounded. The independent block mean
converges in probability to one before the additive term. At fixed width
the eigenvalues of WQWᵀ instead grow as R, so subtracting the trace leaves
order R² variance per block. A fixed prefix also fails the thermal estimate.

The lumped physical area A tends to 4πR² in ratio. For a whole degree ℓ,
the reader sums these ordered estimates with factor 4πRc/(4Aω) per mode.
Its limit is one since there are 2ℓ+1 modes. This supplies the fixed-band
power normalization used in [the latitude comparison](LATITUDE.md).
It gives no consistency result for the separate 64-count pulse fit.

## Conversion to the cylinder

The spatial statement uses angular L² tests on the lifted, band-projected
field. To see why whole projectors converge, take all discrete eigenvectors
through a fixed degree and divide their entries by square root of the
unit-sphere mesh's lumped nodal areas. Their piecewise affine lifts have
Gram matrix tending to I and bounded H¹ norms by the surface estimates.
Along a subsequence they converge strongly in L² by compactness. Lower
semicontinuity bounds the limiting sum of energies by the sum of the first
sphere eigenvalues. The variational minimum equals that sum, with a gap
above the last complete degree. Thus the limiting span must be the entire
corresponding low subspace. Every subsequence has the same limiting
projector. Subtract consecutive projectors to isolate each band.

Use t = chr, τ = t/R and multiply each canonical position by √c before
expanding in harmonics normalized on the radius-R sphere. Undoing S gives
coefficient covariance c/(2ω) times the phase asymptotically. The angular
addition formula therefore gives the [cylinder kernel](LATITUDE.md#the-ideal-comparison)
through any fixed degree D, with x the angular cosine,

    4πR ⟨φ(t)φ(0)⟩ through D → Σ_{ℓ=0}^D Pℓ(x) exp[−i(ℓ+1/2)τ].

The limit is in the stated angular comparisons. It does not control
unsmoothed point readings, growing cutoffs or all recorded histories.
The finite 32-count prefix and 16-count blocks do not obey this scaling.
Their actual errors need separate checks. No claim about an inferred
clock, gain or preparation replaces the supplied calibration here.
