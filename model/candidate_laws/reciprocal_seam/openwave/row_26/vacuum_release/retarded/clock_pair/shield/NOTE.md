# Two identical preparations pull inward. Two equally heavy ones push outward.

At each station, watch the red mark. Give it a known kick and record how fast it starts to move. Both preparations give exactly the same answer. They cost the same work to open. Even the change they produce on a distant exchange is the same. **They differ in how two routes to a landing interfere.** That difference reverses the motion.

With the first preparation at both ends, increasing the rate of exchange at A changes the initial acceleration of red at B toward A at all ten settings. No local phase correction is needed. The leading large-distance term falls as inverse distance squared. **With the second preparation at both ends the full derivative reverses**, including the finite-distance corrections. One can change B alone and obtain the reversal. An observer averaging these two signed readings gets zero, even though the same average would retain a common additional acceleration.

[Design and order of discovery](DESIGN.md) · [Exact electrical cancellation](PROOF.md) · [All 37 contacts](kinetic.py) · [Two preparations](paired.py) · [Records](paired.json) · [Field comparison](drive.py) · [Two regulators](readings.json) · [Finite implications in Lean](Comparison.lean)

## What was weighed

Use the [regular chart and the common schedule](../../ASYMPTOTIC.md). This is a new simulation of probability means, without an archive claim. A and B name the sets of owners in two translated copies of the [inventory](kinetic.py). Use the six-direction field law, fully enrolled, action unit 18, the prescribed minimum on each joint assignment, zero extra sector phases and the c5 transverse reference. The receiver counts its own field comparisons, paired to A by c3. R is the spacing between the two centres along direction 1 in face pitches. Release time uses the local unit-gap exchange hand with the field parked. Its conversion to a proper time is open.

At each centre the four active owners are at axial projections 0, 1/2, 1, 3/2. Read the position of red on all landings. Every owner holds a single. The four possible stock lists in order of **blue** address are

~~~text
blue   lower  red    lower
lower  blue   red    lower
lower  red    blue   lower
lower  red    lower  blue
~~~

There are two additional lowers and ten green singles placed as in the [electrical proof](PROOF.md). Other stocks are upper singles. All alternatives are neutral. In isolation they have exactly the same longitudinal phase. This is a regular-lattice identity. A finite torus is a regulator.

Use equal amplitudes. Reverse the sign on the outside words and multiply word $j=0,1,2,3$ by $e^{ijq}$. Draw $q$ independently at each end. Write $h=\langle\cos q\rangle$ and $b=\langle\cos 2q\rangle$. Sines average to zero.

| Preparation | Choice of q | h | b |
|---|---|---:|---:|
| Inward | Equal weights at ±π/3 | 1/2 | −1/2 |
| Control | 2/3 at zero and 1/6 at each of ±2π/3 | 1/2 | +1/2 |

These were chosen to discriminate the two paths after studying the response. No claim is made that the law selects one. A kick by $k$ multiplies an alternative by the phase of its red position times $k$. With $F=0.96051417759$ the isolated visibility of a four-unit write, the work in unit-gap exposures is

$$
 W(k)=35/2+hF/2-h\cos(k/2)/4 .
$$

Indeed [the replay](paired.py) applies every incident swap, retaining the change on each electric link. Thirty-two of the 34 contacts outside the path cost half a unit, and two exchange like greens. Three internal diagonal halves remain. On the outer contacts there is one interfering pair apiece with coherence $-h/4$ and visibility $F$. The central exchange has coherence $h/4$, zero write and displacement 1/2. The four work readings at $0,\pi,-\pi,2\pi$ are 17.61512854, 17.74012854, 17.74012854 and 17.86512854. The velocity vanishes initially and its derivative in kick units is $[W(2\pi)-W(0)]/8=h/16$. The **red recoil inertia is 32** in both preparations. It is an axial impulse reading on the marker. No mass shell or persistent bound object is inferred.

## From one local comparison to another

A opens all contacts together with exposure $\epsilon f(cs/(2B_0))$ per comparison $s$, using band $B_0=32$. B waits to record 334 or 392, then releases all contacts together and reads the red coordinate $Y$. No initial red or blue address is revealed. Form the change relative to zero drive and differentiate at $\epsilon=0$ before taking any distance limit. This is a derivative at each fixed horizon. A single nonzero exposure and an infinite-time static force are different measurements.

Define $L_0,L_1$ to be the changes in unsigned swap visibility of the near and far blue alternatives for a full high-minus-low source sign comparison. Use each pair with the other colour facing the central seam. The first-order source contribution is linear in the coherence between words. Swapping red with blue writes zero. Other departures from the prepared words have orthogonal stock outputs when A is traced over. The two active swaps each see half the source sign contrast. For the actual preparation with its drive compared to zero, multiply each $L$ by $h_A/2$. This conversion is built from the opening matrix elements in [the local scan](paired.py).

The position acceleration is the expectation of $-[H,[H,Y]]$ for $H=\sum_e(1-S_e)/2$. The coefficient between alternatives $i,j$ of two paths landing together at $z$ is $H_{iz}H_{zj}(2Y_z-Y_i-Y_j)$. The [all-contact calculation](kinetic.py) sums by terminal word and **net electric write**. Diagonal changes cancel and the only remaining displacements are the two outer writes. Their initial alternatives have blue addresses two apart. They carry coherence $-b_B/4$. This gives the exact finite formula
$$
 \partial_\epsilon\ddot Y_B=-\frac{h_A b_B}{32}(L_0-L_1).
$$
The sign change therefore preserves the whole finite work function. The opposite readings do not depend on the asymptotic approximation. A control with an artificial common term checks the average. With errors bounded by $e$ on each acceleration, their mean has error at most $e$. [Lean](Comparison.lean) checks the moment arithmetic, common-term separation, central difference and error bounds, conditional on the contact and field calculation.

## Predict the coefficient before measuring the landings

For source contact $i$ and receiver contact $j$ in $\{0,1\}$, take the two order charge lists $m_i\pm d_i$ in [drive.py](drive.py). Their matrix of cross prices is
$$
 X=(m_i,d_i)^\top G_{AB}(m_j,d_j)/54
$$
with vectors as columns and $G_{AB}$ the owner inverse Laplacian block. Set $\alpha=2sX_{10}$ and $\beta=2TX_{01}$. Use $x+iy=16H_{ij}(T-s)$ from the [causal kernel](../../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel), at separation $R+j-i$ with both dual bonds in direction 0. The source signs and the half weight per contact give
$$
 L_j=-F^2\sum_{i,s} f_s\sin y\,(
 \sinh x\cos\alpha\cos\beta+\cosh x\sin\alpha\sin\beta).
$$
[An independent check](test_drive.py) evaluates the four crossed amplitudes before collecting trigonometric terms. The longitudinal pilot is essential. Both electric phase differences are retained.

Here both mean dipoles can be nonzero. For each station they reverse under $i\mapsto1-i$, while the order difference is a translate with unchanged dipole. Thus $\alpha,\beta=O(R^{-1})$ with the same bounds on scaled derivatives. For fixed $j$ the leading $\alpha$ is independent of $i$ and the leading $\beta$ reverses with $i$, by the longitudinal dipole expansion in [sections 2 and 3](../../ASYMPTOTIC.md). The mixed term is the imaginary part of $\sinh(16H)$ times $\sin\alpha\sin\beta$. After the linear term, the uniform $O(R^{-1/2})$ bound on $H$ gives a total error $O(R^{-5/2})$. For the linear term the smooth-window sum of $H$ is $O(1)$, with the same leading expression for separations differing by one. This follows from the single-factor zero-frequency scaling in section 3, or the $nL$ term summed directly for the longitudinal part. Hence the two leading mixed terms cancel, leaving $o(R^{-2})$. They can be large at finite range.

For the even part the smooth-window quadratic calculation through $o(R^{-2})$ applies unchanged. Both dual projections have square $1/4$. With $g=4^4\pi K^2/(8c)$ and $C_*=F^2g/4$ the result is
$$
 L_j=-\frac{C_*}{2}\sum_{i=0}^1\frac1{R+j-i}+o(R^{-2}),
 \qquad L_0-L_1=-\frac{C_*}{R^2-1}+o(R^{-2}).
$$
The window must be flat at all four arrivals, as it is here. The leading inward coefficient for the first pair is $F^2g/512=1.9272401\times10^{-6}$ per unit drive. **It is a marker response, not an inferred Newton constant.**

| R | Recorded inward slope / leading prediction at 334 | At 392 |
|---:|---:|---:|
| 32 | 4.508 | 9.521 |
| 40 | 1.746 | 3.102 |
| 48 | 1.158 | 1.591 |
| 56 | 1.017 | 1.167 |
| 63 | 0.987 | 1.046 |

Changing covariance extrapolation moves these ratios by at most 1.11% relative in this comparison. This is a numerical sensitivity check. It gives no rigorous finite-distance error bar for the plane. At 32 and 392 the cosine term alone gives 0.998 and the mixed electric term contributes 8.523. The separate impulse sum, for which $s=0$ at insertion, agrees with the leading answer within 0.19% throughout. The impulse sum uses different receiver waits. It cannot replace the continuing drive.

The same one-step interference changes the opening work at B by $(h_Ah_B/4)(L_0+L_1)/2$ per drive. It stays fixed across the two preparations while the actual kick reverses. Identifying a gradient of that work alone with a universal mechanical force fails even on this resonant apparatus. To credit a common gravitational attraction we need an independently identified mass source and a term in the reading that survives these controls, or a theorem selecting a physical preparation and fixing its mass and coupling. A verified implication to that reading would suffice.

From the RER root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair
python -B -m "$p.shield.drive" --verify
python -B -m "$p.shield.paired" --verify
python -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/clock_pair
~~~
