# Sharp AB costs and two withheld returns

**2a.** Among the positive oscillator descriptions of the
[short pulse experiment](q_clock_cost.md), the first seven AB returns
require normalized cost B at least **10.24930373879732**. The eighth
return disagrees with every minimum-cost fit to the seven. The ninth excludes **every four-node fit** to the eight.

[Replay](q_seven.py) · [Exact responses and enclosures](q_seven.json) · [Checks](test_q_seven.py)

Use the [Q release](q_release.md) on Level 202 r3000, shot 0, seed
2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use the AD closure, held material and [calibrated field pulses](q_action.md)
of strength ±s, s=1/6, on AB (1597177764→1597177784). At the holders'
nth continuing field write on fresh simulated copies, take the electric
mean for −s minus that for +s, divided by 2s. These Kₙ start at
9, 35/3, 175/27. The first eight answers use face walks of length at most
seven, all within three layers of an end. An independent control takes
no phase shots. The BD minus AD electric contrast on AB divided by
four starts at one. Its drop at each write times κ/h=54 predicts Kₙ,
since the contrast starts from a unit electric launch and its first
difference obeys the impulse recurrence. This checks the normalization
conditional on the declared bracket and pulse transfer.

## Sharp bound with arbitrary windings

In the normalization of [the two-lag test](q_clock_cost.md),
Kⱼ = ∫ sin(jω) dw + jc and B = ∫ ω dw + c, with nonnegative weights
on ω>0 and optional free response c≥0. This assumes stationary rotation
and the same conjugate measurement and action per field interval.
For n signed returns define L on polynomials of degree below n by

    L(p) = ∫ p(2−2cos ω) sin ω dw + c p(0).

L(1)=K₁ and multiplication by x=2−2cos ω replaces sine j by twice
sine j minus its neighbours. This determines all required moments.
**L need not be positive.** For n=2r+a, a=0 or 1, solve over rationals
for the monic degree-r P with L(xᵃ P xʲ)=0 for 0≤j<r. The replay
isolates r distinct roots bᵢ in (0,2), adds zero when a=1 and certifies
positive weights matching the first r+a moments. Dividing a polynomial
by xᵃP shows this rule integrates L exactly through degree n−1.

Interpolate f(x)=∫₀¹[1−xt(1−t)]⁻¹dt at the positive nodes with values
and derivatives, adding f(0)=1 for odd n. To see why the resulting
polynomial H works even for negative sine contributions, put z=t(1−t).
Before integration the polynomial is

    H_z(x) = [1−(zx)ᵃ ∏ᵢ (z(x−bᵢ)/(1−zbᵢ))²] / (1−zx).

The numerator vanishes at 1/z for z>0. The removable value is understood
there. For 0≤x≤4, |z(x−bᵢ)|≤1−zbᵢ. Thus H≥0 and H≤f below 4,
with equality only at interpolation nodes. Consequently
ω≥sin(ω) H(2−2cos ω) on **every** positive lift, and B≥L(H).
The bound is attained by taking each positive node on the principal
branch and dividing its quadrature weight by sin ω, with the zero mass
as c. Without a free response the seven-lag value is a strict infimum.
Replace the prescribed zero node by a small positive t and solve the
same equations using (x−t)P. Invertibility, simple interior roots
and positive weights persist by continuity.

## Withheld eighth answer

The seven-lag optimum has zero mass .04326831 and three positive nodes
near .30623213, .62325841, .85354143. Equality forces these nodes and
their weights, hence K₈=4.779693161496…. AB instead gives
2743180934579/573956280000=4.779424897274…. Fitting all eight requires
at least 10.24930375313582, attained with four positive frequencies.
The check adds a full winding to each positive line. Every recorded
lag survives but the cost exceeds 60.

Rational bisection and 224-bit ball arithmetic enclose each minimum
within 10⁻¹⁴ above its displayed lower endpoint. In the receipt, integer
v for nodes, masses, dual coefficients, gain and cost denotes an
interval (v,v+1)×10⁻¹⁴. Keep the nominal dual polynomial fixed under
measurement error. At absolute error ε per signed mean the lower
bounds lose at most 6×2.728ε and 6×2.86ε respectively from the
coefficient sums. The withheld comparison above uses exact responses.

## How many different response frequencies?

Count distinct x=2−2cos ω with nonzero net weight, including any free
component at zero. Each contributes rank one to the moment matrix
Gᵣ=(L(xⁱ⁺ʲ)) for 0≤i,j<r, even for signed weights. Seven returns give
G₄ positive definite by the four-node rule. At eight, every four-node
fit must use exactly the roots of the quartic P. Indeed the monic
polynomial vanishing on its nodes satisfies the same uniquely solvable
orthogonality conditions. Frequencies on different windings can change
the price but cannot change the predicted ninth answer.

Use only the pulse **difference** at nine. The eight face steps start
and finish at AB, so the four complete layers there suffice. The
four-node forecast 5.462676606015 differs from AB's
5079282216684403/929809173600000 ≈ 5.462714674043 by .000038068….
The nine measurements admit five nodes, with minimum B between
10.24930375368561 and 10.24930375368562. As at seven, the node at
zero can be perturbed into the interior while preserving every
measured moment and approaching the minimum.

**Resolution of the count.** Allow independent errors ε in each signed
mean, hence 6ε in each Kⱼ at fixed s. All leading minors of G₅ are
positive at all 512 corners for ε=9.04458×10⁻¹⁰, in exact integer
arithmetic after scaling. Convexity forces rank five throughout.
Along errors ΔKⱼ=(−1)ʲ6ε the determinant is negative at
9.04460×10⁻¹⁰. In this short interval both L(xp²) and L((2−x)p²)
remain positive for every nonzero cubic or lower p, by the endpoint
minor tests.

At a determinant zero in that interval, G₄ is therefore positive
definite. Compress multiplication by x to the cubics using this inner
product. Its spectrum lies in (0,2), and 1 is cyclic since the first
four powers give the monomial basis. The characteristic quartic is
the monic orthogonal polynomial by the resulting companion matrix.
Singularity of G₅ makes it orthogonal also to x⁴. Polynomial division
now integrates through degree eight at those four nodes. Each weight
is positive by applying L to the square of its cubic Lagrange basis
polynomial. This constructs a positive four-frequency fit inside the
larger error box. The threshold concerns only the signed contrasts.
It assumes no separately constrained common-mode means.

**2b.** Under the separate mixed-work transfer B=81(d+δ) and d=1/9,
seven returns require δ>0.01542350294. Sharpness here concerns only
the scalar AB histories. A scalar fit need not realize the common
displacements, other contacts, a controller payment or proper time.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_seven` from RER.
