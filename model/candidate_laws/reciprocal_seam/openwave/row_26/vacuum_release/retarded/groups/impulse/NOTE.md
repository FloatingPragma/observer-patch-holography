# One source opening and a sequence of receiver trials

**A single source opening suffices for the integrated inverse-square response.** No timed correction or phase operation on pairs of source locations is needed. Individual receiver trials give both signs. At 64 pitches, the response is inward after 164 field comparisons and outward after 169. Adding the trials gives a different observable from the acceleration at any one release.

[Design](DESIGN.md) · [Calculation](pulse.py) · [Records](pulse.json) · [Checks](test_pulse.py) · [Repeated source](../NOTE.md)

## What the stations compare

Use the [same neutral inventories and isolated scans](../SCANS.md). Station A opens all incident contacts once at preparation, with common exposure $a$ per contact. A path out of its ring has no interfering source partner at first order. After the opening A parks its stocks. At station B each group of six owners counts $n$ local field comparisons from the paired preparation under c3. On fresh trials for each $n$ they cancel their **own** isolated wait phase, including the pair terms, and stop each member using its local kick and odd-work readings. They open every receiver contact together and record all final positions. These are simulated means on the regular chart. They use the declared field, initial minimum electric fields and transverse c5 reference.

Let $X_n$ be the inertia-weighted receiver position, dots refer to its separate exchange hand and $N$ point from A to B. Compare with a parked copy at $a=0$ and report

$$
 L_n=-N\cdot\left.\partial_a\ddot X_n\right|_{a=0},
 \qquad I_T=\sum_{n=0}^{T}w_n L_n,\qquad
 w_n=f\!\left(\frac{c(T-n)}{2B}\right).
$$

The [smooth ramp](../../ASYMPTOTIC.md#one-schedule-for-every-receiver) now weights **trials**. There is no source action at $T-n$. The band scale is $B=32$, with $T=334,392$ for every placement. One can sample lags in proportion to $w_n$ and multiply the average by $\sum_n w_n$, about 256.116 or 314.116 respectively. This normalization matters. The average alone would have an extra inverse band scale. $I_T$ sums an acceleration derivative per source exposure over paired field records. No conversion of field records into proper time or into the release hand is assumed.

## Why the coefficient survives

Take one source edge $i$ on ring $a$ and one receiver chord $j$ on ring $b$. Write $z=q_aq_b H_{ij}(n)=x+iy$ with $H$ the [causal kernel](../../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel), adding the consecutive unit writes for a two-hop chord. The order of the two source words enters the phase before insertion for zero field steps, so $\alpha=0$ **exactly**. After insertion a receiver comparison acts within a single source word. Its two alternatives have the same isolated source cost, which cancels. The receiver phase $\beta$ is $n$ times the difference of the cross energies at the two receiver endpoints, with the two active source placements averaged. All other source placements are summed with their independent uniform probabilities. This leaves the source and receiver cross interaction intact.

Let $F_{1a}$ be a single-hop visibility and $F_{rb}$ the receiver visibility at hop count $r=1,2$. The real winding correlations are $h=1/2$ at the source and $h_r$ at the receiver. The complex receiver visibility derivative from this edge before stopping is

$$
 Z'_{ij}=\frac{hF_{1a}}{3}\, h_r F_{rb}\,
 \mathbb E[e^{i\beta}]\,\sinh x\,\sin y.
$$

The source factor is twice its adjacent coherence $h/6$ times $F_{1a}$. The kernel is $\operatorname{Im}\cosh z$. It vanishes before the causal pilot arrives. The parked visibility uses the average over all source words without conditioning on an edge. Both are evaluated at the actual lag $n$. The receiver's nearest work and differentiated rest kick are recomputed at each lag. The [two-hop commutator](../NOTE.md#phase-and-landing-audit) then gives the change in the count at each corner, including the kick correction. The leading kernel needs no cancellation of a term proportional to $\sin\alpha$.

Here is the error estimate for fixed-size groups and $B\le R\le 2B$ as $B$ grows.

1. Each source word is neutral. Its cross difference on a fixed receiver chord is $O(R^{-2})$, giving $\beta=O(R^{-1})$ on the window. For the unconditioned parked average the mean source dipole vanishes. Thus the imaginary parts of the parked visibilities are $O(R^{-2})$ by the [longitudinal estimate](../../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient). The [work Hessian](../../RECOIL.md#why-a-small-rest-setting-exists) tends to $h F_{1b} I/6>0$. The small stopping kick is $O(R^{-2})$.
2. Uniformly on the contributing lags, $|H|=O(R^{-1/2})$. Hence the real impulse derivative is $O(R^{-1})$ and its imaginary part is $O(R^{-2})$ even after the small kick. Differentiating the zero-velocity condition gives a kick derivative $O(R^{-2})$. In the real two-hop comparison the kick derivative multiplies the imaginary parked visibility. The initial kick changes the real impulse derivative by $O(R^{-4})$ as well. Both effects sum to $O(R^{-3})$.
3. In the remaining real term, $\cos\beta-1$ is $O(R^{-2})$ with every fixed derivative in $n/R$. The [positive-frequency estimate](../../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient) bounds the weighted quadratic kernel by $O(R^{-1})$ and controls higher powers. Thus dropping this cosine costs $O(R^{-3})$ after smooth summation. This uses the signed sum, since a bound by absolute values alone would not suffice.
4. The remaining sum is precisely the [angular contraction](../SCANS.md#why-the-angular-sums-apply) for each pair of rings. Bounded translations of their centres affect only the remainder. For $m$ identical source groups and the scanned receiver, with the zero-exposure derivative taken first,

$$
 I_T=\frac{m\pi K^2 A_s B_p}{128 c R^2}+o(R^{-2}).
$$

The local scans predict $2.21260036\times10^{-6}$ for the single-group numerator in chart units. The alternate receiver winding changes the sign of $h_2$ at fixed $h_1$. Its count derivative is reversed at **every lag**, including the rest adjustment. The equal mixture cancels this whole response.

## What the finite comparison shows

| Source groups | Range | $I_{334}$ | $I_{392}$ | $I_{392}$ / leading |
|---:|---:|---:|---:|---:|
| 1 | 32 | $2.18203\times10^{-9}$ | $2.18204\times10^{-9}$ | 1.00986 |
| 1 | 64 | $5.41339\times10^{-10}$ | $5.41460\times10^{-10}$ | 1.00236 |
| 2 | 32 | $4.86661\times10^{-9}$ | $4.86664\times10^{-9}$ | 1.12615 |
| 2 | 64 | $1.11202\times10^{-9}$ | $1.11206\times10^{-9}$ | 1.02933 |

All 28 weighted sums are inward for the unit winding. The ratios range from 1.00213 to 1.01099 for one source and 1.02856 to 1.12616 for two. Every sampled series has both signs. The [two landing records at 64](pulse.json) give $L_{164}=1.05618\times10^{-8}$ and $L_{169}=-4.38485\times10^{-9}$ for one source. Changing the covariance extrapolation moves the first-window sums by less than 0.060%. That is a sensitivity check only. At the shortest doubled placement the integrated result differs from the [repeated exposure](../records.json) by up to 25.5% of the latter. The common coefficient describes the limit.

The [tests](test_pulse.py) sum both source and receiver orders and every four-ring spectator placement on an asymmetric test input. A separate matrix calculation of the full double commutator uses two entangled, disjoint packets with commuting shifts on a shared cyclic register. It checks the landing reduction including outside endpoints. The register tests the algebra only. Propagation in the experiment uses the original field kernels.

This removes one source control from a measurable response. It still requires a prepared impulse, multiple receiver trials, receiver phase calibration and a choice of winding. It establishes neither persistent acceleration at fixed distance nor a universal gravitational strength.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups.impulse
python -B -m "$m.pulse" --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/groups/impulse
python -B -m pytest -q -p no:cacheprovider -W error "$d/test_pulse.py"
~~~
