# How the charge receives work

**1 · The loss of the colour mark and the two switch
readings determine the change in mean charge energy.**
The receiver can infer two dispersion parameters from
two changes if both intervals resolve the shape.

[Readings](README.md) · [Generator](collision.py) ·
[Counts](counts.py) · [Inversion](inference.py) ·
[Holdout](PREDICTION.md)

## What is calibrated on v4?

Use the [six-cell comparison](../../../../openwave/row_23/flow_vertex.md)
on release `20261203-electric-seams-v1`, Level 4,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The ordered cells are

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986).

These are calculated follow-ups. For 132 placements of
the compensated lower and colour 1 among ten vacancies,
compare charge and flux changes across two continuing
records including waits. The exterior is parked. With
the resulting incidence B, a coherent bypass of the
first contact gives a relative phase table W with

    −BᵀWB = 12κ I + (g−3κ) BᵀB.

The projections at eigenvalues 2−√3 and 3 give exchange
g ≃ .7853981634 and electric coefficient κ ≃ 1/108.
The slower exchange control gives g ≃ .6283185307.
For computed bypass probabilities accurate to 10⁻⁹ the
two projected errors are at most 288 × 10⁻⁹ each under
the stated phase assumptions. The slope error is below
212 × 10⁻⁹ and the intercept error divided by twelve is
below 29 × 10⁻⁹. Allow 4 × 10⁻⁷ on both g and κ.

Assign that exchange strength to a contact on a separate
guide. The weaker contact uses the control calibration
and keeps free travel fixed. This assignment and the
identification of one charged step with one colour cell
are construction choices.

## Which modes reach the contact?

Use a ring of 2048T cells along the third guide axis.
Write kⱼ = 2πj/(2048T). Keep charge index p and mark
index q with p+q=P and |p|,|q| ≤ 651. Use total P = 96
and 320 for inference, 192 for comparison. Energies
below are in radians per T counts.

The [relative colour sweep](../TRAVEL.md) at displacement
k from the carrier π has determinant one and half trace
cos²(k/2). One sweep takes two continuing counts.
Choose the positive frequency branch, setting zero at
the degeneracy. This gives

    γ(q) = T arcsin(|sin(k_q/2)|/√2).

Use the [filled guide](../packet/PRICE.md) with charge
speed v, rest link a = π/16 and axial pitch k = k_p.
The ordinary v is 1/(2√2). Write J for reversal and S
for the lower shift. Diagonalize the real symmetric
matrix (dI−2S)J with d = 1+(1−cos k)²/2. Keep the root
of smallest magnitude with vector wₚ. The root is
positive on these settings. Multiply it by aT to get
xₚ. The motion term anticommutes with the rest block.
The two energies in magnitude and the selected port are

    tₚ = T |sin k|,      Eₚ = √(xₚ²+v² tₚ²),
    uₚ = |wₚᵀw| √[(1+xₚ/Eₚ)/2] / √2048.

Here w is the [end profile](../packet/bank.py) from two
inverse iterations at zero pitch. The port uses spin
X positive and the pair (w,sJw)/√2. L adds at k with
s = 1. R removes from the occupied band at −k with
s = −1. Project the port onto the relevant band and
normalize to select the incoming spin at each p. Choose
its phase to give positive port overlap. The projector
diagonal gives the square root above for both signs.
The [full matrix test](test_collision.py) checks this
reduction directly.

Use the Fourier basis of the chosen neutral branch to
define its cell labels. Coincidence with the charge port
has matrix entries given by both port overlaps divided
by 2048T at fixed P. Summing over the common cell enforces
total pitch conservation. Multiplication by T gives
the effect uuᵀ with norm at most 1303/2048. The branch
projection can require operations across the ring.
Coincidence in these labels has no proof of locality on
the v4 hardware.

## What does the switch pay?

At entry set ψₚ = cos(πp/16) exp(−iπp/2)/√8 for |p| < 8,
zero elsewhere. The separation is centred a quarter
ring apart. The common position is uniform. Propagate
for 3072T counts with

    H = diag(Eₚ + γ(P−p)) + g uuᵀ.

This evolution is reversible by reversing the turn.
On separate copies at entry and exit, measure the yes
rate b of uuᵀ. The controller supplies g bᵢ on engagement
and recovers g b_f on release. No electric segment
changes. Conservation of the expectation of H gives

    ⟨E⟩_f − ⟨E⟩ᵢ = ⟨γ⟩ᵢ − ⟨γ⟩_f + g(bᵢ−b_f) = D.

Any constant per lower cancels. Adding .09 to every
diagonal provides a direct phase control. The equality
concerns means on identically prepared copies.

## How is the loss measured?

A coherent clock question with hT extra counts on the
free mark gives yes rate (1+⟨sin(hγ)⟩)/2 for odd h from
1 through 63. Expand the powers of sine in the polynomial

    Σⱼ binom(2j,j) sin(γ)^(2j+1) / [4ʲ(2j+1)],    0 ≤ j ≤ 31.

This recovers the mean through the series for arcsin.
Here γ < .708 and |sin γ| < .651. The omitted tail is
at most .651⁶⁵/(1−.651²). With Fourier coefficients F
the loss error allowance is 4ε Σ|Fₕ| + 2 × 10⁻¹⁰.
A switch with uncertainty δg adds 2ε(g+δg)+δg|bᵢ−b_f|
using the measured rates.

Use seed 4077605825 and N = 2⁵⁰ synthetic attempts per
question. Include all bins, both signed and folded
cumulative distributions, and the held questions.
The [count test](test_records.py) checks the budget
B = 2²⁰ including the terminal comparisons. For this
recoil panel Hoeffding's inequality and a union bound
give simultaneous coverage of at least .99 for the
ideal draws with

    ε = √[log(2B/.01)/(2N)] + 10⁻¹⁰ ≃ 9.235 × 10⁻⁸.

The extra allowance is numerical. The separate work
store has its own bounds. The two pitch records use
independent copies and must agree in cumulative
probability within 2ε after mapping q to P−q.

## How can both rest energy and speed be unknown?

Write x = x₀. Replacing xₚ by x changes each energy
by at most aT k⁴/8 < δ = 2.4 × 10⁻⁸ from the norm of
the change in the rest matrix. Add 2δ to each difference
error. Set z = x²/(x²+v²) and A = v√(1−z). Then

    Eₚ − x ≃ A Kₚ(z),
    Kₚ(z) = tₚ² / [√(z+(1−z)tₚ²) + √z],     K₀ = 0.

The limiting shapes are tₚ and tₚ²/2. On this aperture
K increases with |p|. Summing by parts bounds the error
of its measured expectation by ε max K uniformly in z.
For each interval of z bound the two radicals separately
by their endpoints. Apply lower and upper values to the
signed changes of frequency, reversing bounds for negative
terms. Widen by 2ε max K for the two histograms.

For each launch divide the interval for D by the positive
interval for the rise in mean K. Require resolved positive
increments. Intersect the two resulting A intervals.
Divide [0,1] into 128 parts and keep the hull of every
surviving part. Repeat six times. Reject an empty set or
a surviving endpoint. Enclose v = A/√(1−z) and
x = A√z/(1−z) on the final box. Repeat with the neutral
pitch counts and require both estimates to overlap.
The inversion uses no assumed value of x or v. Other
dispersion families can agree at these two launches.
