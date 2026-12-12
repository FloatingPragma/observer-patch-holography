# Can one local metric explain the recoil and the light?

**The stopped tag responds differently to radial and transverse kicks. Light keeps the same speed in both directions.** The recoil difference predicts the independently read initial acceleration to within 0.50% on all 14 comparisons. The mismatch with light rules out identifying these two readings directly with a common point-particle metric. A finite packet can change its response even in flat geometry.

[Design](DESIGN.md) · [Work readings and derivatives](readings.json) · [Pulse readings](light.json) · [Independent checks](test_recoil.py) · [Finite identities in Lean](Recoil.lean)

## What changes when the source does more work?

Use the [stopped six-owner release](../RECOIL.md) on the [regular periodic calibration](../release/NOTE.md). The four-site source is neutral. A lower exchanges with a colour across the middle contact. The other two placements of the lower are quiet. Average over both outer placements and six edge choices on fresh copies. The source work difference for sign mean $-1/4$ relative to zero is $F_A/16$. The moving probe is a lower among upper singles, compensated by three parked colours.

The receivers first use the calibrated isolated wait phases. They set their mean launch velocity to zero by a linear phase kick $k$. At release they measure the sum $W$ of the six local odd probabilities on separate copies. For a unit test axis $e$ at 0°, 60° or 120°, the velocity and its derivative with respect to a further kick are

$$
 e\cdot V=\frac{W(k+\pi e)-W(k-\pi e)}4,\qquad
 e^\top B e=\frac{W(k+2\pi e)-W(k)}8.
$$

These finite differences are exact on the six bonds. $B$ is a mobility in pitches per exchange exposure per unit phase gradient. At each setting the receivers keep all outcomes. The same $k$ is used at the four twists. On changing the source, the stopping procedure is repeated using only the work tests.

Write $\delta$ for the higher-minus-lower derivative at zero source rate divided by the independently measured work gap. In particular $\delta W$ includes $\nabla_k W\cdot\delta k$ at each twist. In a radial unit direction $N$ and its perpendicular $T$, form

$$
 J=\frac{N^\top\delta B N}{N^\top B N}
   -\frac{T^\top\delta B T}{T^\top B T}
   =\delta\log(B_{rr}/B_{tt}).
$$

The [replay](survey.py) uses the [stopping derivatives](../release/recoil.json) and recomputes the one-hop response by summing both signs of each electric write. In the [retarded notation](../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) put $x+iz=qpH_{uv}$, with the writes oriented as in the replay, $|qp|=12$. Include the receiver twist in $\beta$. Summing the four imaginary parts of $\exp[-\sigma\tau(x-iz)-i\sigma\alpha-i\tau\beta]$ gives

$$
 -4\sin z\,[\sinh x\cos\alpha\cos\beta+\cosh x\sin\alpha\sin\beta].
$$

Per slot, edge, outer placement and probe bond the work derivative multiplies this sum by $-F_1/144$ and the slot weight. The factor is $-1/(6\cdot12\cdot2)$ from the work sum, source lottery and conversion of the four signed terms to visibility per work gap. The quiet orders contribute to the stopping correction as well as to the baseline. The [test](test_recoil.py) varies all phases and the kick independently and differentiates a separate complex-amplitude expression. Omitting the stopping term fails that check.

## Why the split predicts the landing change

Let $b$ be the unit dual bond direction and $x_b=b\cdot N$. A physical one-hop step is $d_b=b^\perp/\sqrt3$ up to sign. The [integrated front](../ASYMPTOTIC.md#4-first-differences-of-the-front) gives $\pi K^2(a\cdot N)^2x_b^2/(2cR)$ at leading order for source direction $a$. Averaging the source directions contributes $1/2$. The quadratic coefficient in the visibility derivative is $-F_1 q^2p^2$. Thus a bond's real visibility changes by $-2F_1 J_0 x_b^2+o(R^{-1})$, where

$$
 J_0=\frac{\pi K^2 q^2p^2}{8cR}.
$$

Here $F_1$ is the single-hop visibility. The [rest correction](../RECOIL.md#why-cancelling-velocity-preserves-the-leading-acceleration) is subleading because the residual phase is $O(R^{-2})$ and the kick derivative is $O(R^{-1/2})$. The undisturbed mobility tends to $F_1 I/6$. Dividing each diagonal response by this baseline cancels $F_1$. The six directions give $\sum x_b^2=3$ and $\sum x_b^4=9/4$, hence

$$
 \frac{\delta B_{rr}}{B_{rr}}=-J_0/2+o(R^{-1}),\qquad
 \frac{\delta B_{tt}}{B_{tt}}=-3J_0/2+o(R^{-1}).
$$

It follows that $J=J_0+o(R^{-1})$. For the same flat part of the source-rate window the [two-hop landing calculation](../ASYMPTOTIC.md#5-the-released-probe) gives inward acceleration derivative

$$
 -N\cdot\delta\ddot X
 =\frac{F_2 q^2p^2\pi K^2}{128cR^2}+o(R^{-2})
 =\frac{F_2 J}{16R}+o(R^{-2}).
$$

This relation uses two distinct observer readings of the same retarded response. It applies to the initial release in the specified timing window. A change of the slope of the source schedule at arrival can alter the acceleration coefficient. No force or universal gravitational constant was fitted.

| Field comparisons | Pitches | Measured $J$ | Inward from $J$ | Inward from landings |
|---:|---:|---:|---:|---:|
| 334 | 32 | 1.88118 × 10⁻⁵ | 3.43270 × 10⁻⁸ | 3.41577 × 10⁻⁸ |
| 334 | 64 | 9.40168 × 10⁻⁶ | 8.57790 × 10⁻⁹ | 8.56453 × 10⁻⁹ |
| 392 | 32 | 1.88120 × 10⁻⁵ | 3.43273 × 10⁻⁸ | 3.41589 × 10⁻⁸ |
| 392 | 64 | 9.40173 × 10⁻⁶ | 8.57794 × 10⁻⁹ | 8.56755 × 10⁻⁹ |

The coefficient $R J_0$ is 0.000601617902 and $F_2=0.934275861$. The two off-axis receivers and the later readout are included in the 14 comparisons. The largest fractional discrepancy in $J/J_0$ is below 0.061%. The [coarser covariance](../release/NOTE.md#resolution-and-controls), keeping the original rest kick and its derivative fixed, changes $J$ by less than 0.145%. These checks use simulated means and share the same preparation, field solver and launch calibration. They do not bound sampling error, period extrapolation error or a fixed nonzero drive at arbitrarily large range.

## A local optical comparison that can disagree

On matched copies keep the stocks parked for the optical reading. Launch a unit loop, its reverse and a blank at the receiving hexagon. Compare the first six magnetic readings at the centre and its six neighbours. The [pulse replay](light.py) uses two different incoming fields with balanced magnetic flux. It tests the signed subtraction separately from the source calculation.

Under the free c2 step, differences between these matched trials obey the homogeneous linear update. For a common incident state, even if correlated with the parked tag, a loop displacement shifts the field operators by a fixed vector. Conjugating by the linear evolution transports that vector independently of all background expectations. This argument requires an additive launch and no intervening local material operation. The nearest remote source is 32 pitches away. No response from it to the new pulse can reach the six-step test.

The first signed return is $-2$ at the centre and $g_i=1/3$ on each neighbour. The squared phase-speed tensor from the second spatial moment of the regular step is

$$
 C=\frac{h}{2}\sum_i g_i b_i b_i^\top=I/6,\qquad h=1/3.
$$

This is the long-wave coefficient inferred from the stencil. The [angular calibration](../../../operational_coarea/rotating_rim/return_area/SPEED.md) checks the regular dispersion separately. The integer recurrence reproduces all six readings. Decreasing the two opposite horizontal detector gains by $1/128$ changes the inferred ratio to $191/192$. This is a synthetic sensitivity test. The local optical ratio itself stays one for either source history.

## Which interpretation fails?

In a common static chart with lapse $A$, inverse spatial metric $g^{ij}$ and a canonical **point** Hamiltonian $A\sqrt{m^2+g^{ij}p_i p_j}$, the Hessian at rest is $(A/m)g^{ij}$. For null signals the squared phase-speed tensor is $A^2g^{ij}$. Thus $B$ and $C$ would be proportional if the kick measured canonical momentum up to a scalar and the two meters used the same geometry, up to scalar unit conversions. Even a source-dependent common scalar cancels from a directional ratio. The observed recoil split is positive, while $\delta\log(C_{rr}/C_{tt})=0$.

**Finite packet control.** In flat space take opposite momenta of magnitude $P$ along each axis, with total radial fraction $w$ and transverse fraction $1-w$. The four alternatives have the same energy $E=\sqrt{m^2+P^2}$ and zero mean velocity. The mean Hessian is diagonal with entries $1/E-wP^2/E^3$ and $1/E-(1-w)P^2/E^3$. At $m=P=1$ changing $w$ from $1/2$ to $3/4$ moves the ratio from 1 to $5/7$ without changing light. This is a counterexample to inferring a metric from a scalar mass and zero mean velocity alone. It does not assign that momentum distribution to the ring.

The [Lean file](Recoil.lean) checks the six angular moments, split coefficients, acceleration arithmetic, cancellation of a varying scalar and the nonzero spread effect. The field asymptotics and the physical interpretation of the packet remain separate. Applying the point-particle inference to a real probe would need control of its momentum spread, supports and internal response, a common clock and phase calibration, and the same local metric for the two measurements. This test excludes that direct identification for the stopped tag. It leaves the motion of a freely translating neutral body and the gravitational interpretation open.

## Replay

From RER with the sibling Collider checkout and Lean dependencies available run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.optical_recoil
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/optical_recoil
python -B -m "$m.survey" --verify
python -B -m "$m.light" --verify
python -B -m pytest -q -p no:cacheprovider "$d/test_recoil.py"
f="$PWD/$d/Recoil.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~

Without the verification flag each replay writes its JSON to standard output.
