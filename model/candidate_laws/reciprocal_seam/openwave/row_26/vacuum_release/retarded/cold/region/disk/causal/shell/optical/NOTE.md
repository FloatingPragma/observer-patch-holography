# What light and two spatial surveys predict about a release

**Light fixes a sum. Subtracting an independent spatial measurement gives the pull.** In a static spherical comparison two spatial cuts and optical lengths predict an average acceleration without a local pressure reading. A third cut can bracket the individual release at the middle radius. The same three cuts expose a problem with using raw disk entropy as the exact fixed-volume reading.

[Design](DESIGN.md) · [Interval replay](read.py) · [All bounds](readings.json) · [Checks](test_ruler.py) · [Lean scalar proofs](Ruler.lean) · [Moving source](../NOTE.md) · [Changing light path](../LIGHT.md)

## A joint test with no chosen pressure

Use the first variation of a static spherical exterior about a common flat blank. Subtract common backgrounds. Set $c=1$ for the geometric calculation. Stations hold their areal radius $R$, read a lapse $1+\phi(R)$ and assign radial length $(1+h(R))dR$. Keep the [shell normalization](../NOTE.md)
$$
 M=\int_{B_R}\delta G_{00}\,d^3x=8\pi R h,\qquad
 Y=-8\pi R^2\bar a=8\pi R^2\phi' .
$$
Here $\bar a$ is the initial areal acceleration of an observer released from rest on its own clock, outward positive. A regular centre or the corresponding inner mass datum fixes the integration constant. Positive constant $Y$ gives inverse-square attraction. The ordinary coupling still requires a work calibration.

A reference station times guided radial returns and returns around short circular arcs at neighbouring stations with a common transfer of clock units. Subtract turnaround and guide effects. The static null metric gives the radial optical differential $d\lambda=(1+h-\phi)dR$ and optical circumference radius $U=R(1-\phi)$. A constant first-order change of reference clock multiplies both by the same factor. In particular
$$
 O=4\pi U(1-dU/d\lambda)=4\pi R(h+R\phi'),\qquad
 \boxed{Y=2O-M}.
$$
The clock normalization cancels. This identity also follows from the radial Einstein equation with $Y-M=4\pi R^3\delta G_{rr}$. Only the static null and free-clock interpretations enter the first derivation. The two required intervals must be measured on the same preparation.

A finite survey avoids local differentiation. Average over $a\le R\le b$ with weight $2R\,dR/(b^2-a^2)$. Put $F_R=2\delta V_R-R\delta A_R$. The spatial identity $F'_R=RM$ and the optical identity give
$$
 Q=\langle M\rangle=\frac{2(F_b-F_a)}{b^2-a^2},\qquad
 \langle O\rangle=\frac{8\pi}{b^2-a^2}\left[\int_a^b U^2 d\lambda-\frac{U_b^3-U_a^3}{3}\right],
 \qquad
 \langle Y\rangle=2\langle O\rangle-Q .
$$
In the integral the limits name the same stations. The term in brackets already vanishes in the blank. Its first variation needs no reidentification of labels. It is the excess optical volume divided by $4\pi$. An optical error $e_O$ and spatial error $e_Q$ cost at most $2e_O+e_Q$ before adding linearization, path, symmetry and release errors. This is an integrated observable. Sampling it at a finite set of stations also needs interpolation or interval bounds. The [tests](test_ruler.py) integrate independent radial and angular readings with a variable mass and a lapse of different shape.

For three cuts $a<b<d$ with nonnegative rest curvature $K=\delta G_{00}$ on the intervening shells, monotonicity gives $Q_{ab}\le M(b)\le Q_{bd}$. Hence
$$
 2O(b)-Q_{bd}\le Y(b)\le 2O(b)-Q_{ab}.
$$
Expand the bounds by the corresponding measurement errors. If both slopes equal the same constant optical coefficient, monotonicity forces $M=O=Y$ throughout. This gives a pointwise prediction without assigning a stress tensor on the chart. In particular, if $Q=2\pi W/(\eta c)$ and $O=Q$ throughout in these units, then $\bar a=-W/(4\eta c R^2)$ in length time. Identifying $W/c$ as independently weighed mass and establishing $\eta$ per proper area remain essential.

## Which clock completes a measured optical law?

Suppose only that $O$ is constant over a finite interval. For example, the [cold material symbol](../../../../../../../../../row_27/phase_source/stationary/medium/autonomous/flight/recoil/NOTE.md) would give $O=8\pi(3a_{\rm light}/2)$ under its stated continuation. Define $D=M-O$, $u=dM/d\log R$ and $\beta=1-\gamma^{-2}>0$ for a calibrated boost factor $\gamma$. For the radial and tangential Einstein stresses $P_r,P_t$, linear spherical geometry gives
$$
 4\pi R^3(K,P_r,P_t)=(u,-2D,D-u).
$$
Indeed $K=2(Rh)'/R^2$ and $P_t=P_r+RP_r'/2$ by static conservation. Average the contractions for two opposite velocities and divide by $\gamma^2$. Nonnegative results in both directions require
$$
 u-2\beta D\ge0,\qquad (1-\beta)u+\beta D\ge0.
$$
Adding twice the second to the first gives $u\ge0$. If $K=0$, the two signs **force** $D=0$ at any nonzero speed. A measured bound $u\le t$ and directional allowances $e_r,e_t$ instead give $-(1-\beta)t-e_t\le\beta D\le(t+e_r)/2$. No boundary at infinity is required. The [Lean proofs](Ruler.lean) check the scalar implications. The geometry and the optical integral are analytic.

For the cold symbol, treating equal counters as proper clocks gives $M/(8\pi)=3a_{\rm light}$ and fails the radial sign. The isotropic fixed-wave-vector clock gives $M/(8\pi)=a_{\rm light}$ and fails the tangential sign. The pressure-free value passes both. These are controls. Positivity is a hypothesis on the **contrast**, and positivity on the two preparations separately does not imply it. [One-sided record ceilings](../stress/pooled/NOTE.md) would need the same proper regions and a nonnegative entropy derivative.

## A weaker sign test with one pair of moving observers

Keep constant $O$ but allow $K\ne0$. Radial positivity alone gives $D(R)\ge (R/a)^{2\beta}D(a)$. For this paragraph use the outer interval $[a,d]$, $Q=Q_{ad}$ and $L=2F_a/a^2\le M(a)$, the last inequality following for nonnegative inner rest curvature. Then
$$
 J=\frac{(d/a)^{2+2\beta}-1}{(1+\beta)((d/a)^2-1)}-1,\qquad
 Q\ge M(a)+J[M(a)-O],\qquad
 Y(a)\ge L-2(Q-L)/J .
$$
The bound costs $(1+2/J)e_L+2(e_Q+B)/J$ if the lower estimate $L$ is too high by $e_L$, $Q$ too low by $e_Q$ and the integrated growth estimate short by $B$. With radial error $u-2\beta D\ge-e_r(R)$ one can take $B$ to be the weighted average over $R$ of $\int_a^R(R/t)^{2\beta}e_r(t)\,dt/t$. A nonconstant $O$ needs an additional allowance or the preceding general identity. The sign test requires no fitted value of $O$.

## Do three actual disk readings agree?

Use the [same two streams](../NOTE.md) on 61 faces, paired counts and phase work on both periods. Add the intermediate group of 517 faces to the 241 and 931. Use nominal equal-area radii, with ratios given by square roots of the counts. On each group compare the entropy slope of a hidden mixture of opposite displacements to its blank. The table uses the disk estimator $Q_{ij}^{\rm disk}=c(R_j\sigma_j-R_i\sigma_i)/[\pi(R_j^2-R_i^2)]$ divided by phase work. Its conversion to geometry would require $\eta F_i=R_i\sigma_i$ on the same proper regions, up to controlled errors.

| Period | Age | Central tour, inner pair | Outer pair | Outer minus inner, all inputs | Inner release score at $\gamma=3$, lower bound |
|---:|---:|---:|---:|---:|---:|
|192|0|1.000248|0.999592|−0.102722 to 0.046989|0.168420|
|192|1|1.000234|0.999588|−0.102721 to 0.046982|0.158928|
|192|2|1.000191|0.999576|−0.102719 to 0.046960|0.125131|
|384|0|0.994151|0.993678|−0.103632 to 0.041754|0.171710|
|384|1|0.994142|0.993674|−0.103631 to 0.041746|0.162969|
|384|2|0.994115|0.993660|−0.103628 to 0.041724|0.131973|

Arb verifies the quadratic form bounds for all 122 real launch coordinates, including superpositions. It verifies witnesses of both signs at every age. The last column is a **conditional score** in units of $2\pi W_{\rm phase}/(\eta c)$. It tests the spatial inputs for the inner release estimate. No boost or static optical law has been measured on this freely moving source. The [dynamic average](../stress/pooled/NOTE.md) uses different assumptions.

**Can we recalibrate the three radii once?** Test three purely electric streams, individually constant on the central face, its six neighbours or the six faces at distance $\sqrt3$, zero elsewhere. Form the matrix with rows given by these launches and columns $c\sigma_i/(\pi R_i W_{\rm phase})$. The verified determinants are between $3.82$ and $5.07$ times $10^{-6}$ on period 192, and between $-7.99$ and $-6.36$ times $10^{-6}$ on period 384. For an empty annulus $M$ is constant, even if the interior changes. Every triple of $F$ values must lie in the span of the constant vector and the three squared radii. Multiplication by any fixed nonzero gains at the cuts and by a normalization per launch preserves rank three. No common choice of radii and such gains can therefore make these raw readings exact empty-annulus surveys for all three launches. This is an exact obstruction for a restricted instrument. It gives no exclusion for finite tolerances, source-dependent footprints, different observables or nonzero annular curvature.

The minimal comparison is now explicit. On a single preparation calibrate the spatial difference of two regions and the optical integral through that same layer. A third spatial group tests constancy. The disk experiment and the stationary material experiment are different preparations. Their numbers cannot be substituted for each other.

From RER with the disk dependencies run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.optical
python3 -B -W error -m "$m.read" --verify
python3 -B -W error -m pytest -q --pyargs "$m.test_ruler"
f="$PWD/$(echo "$m" | tr . /)/Ruler.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
