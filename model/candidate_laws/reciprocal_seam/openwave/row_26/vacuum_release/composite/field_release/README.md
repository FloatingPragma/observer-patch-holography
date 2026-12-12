# A heavier energy reading and a delayed inward response

The neutral source and probe can exchange a signal. **Raising the measured source work by $132/365$ exchange units at fixed material inventory gives an inward change at both distant receivers.** The first nonzero term arrives after four field records at face 43 and six at face 21. The two receivers have a second test. A change that leaves the source work fixed gives a much larger signal of the opposite sign after twelve records. The response depends on how the source emits an electric disturbance.

The advancing field also gives a small inward effect of the **geometry alone**. At one field record the isolated probe’s velocity falls as inverse range to the **fourth** power in the mesh limit. For the two-body experiment the phase-switch contrast vanishes in the limit of frequent field advances per unit exchange exposure on the tested chart. None of these tests identifies ordinary gravity.

[Release and records](motion.py) · [Predictions](readings.json) · [Exact phase separation](gap.py) · [Range coefficient](slope.py) · [Independent tests](test_motion.py)

## One source switch and two exchange windows

Use the [local swaps preparation](../README.md#what-the-receivers-can-compare) with its six colour exits around each lower, $\eta=1/33$, $Z=1+6\eta^2$ and diagonal gap $g=33/2$. Source owner 0 touches the pentagon. At faces 43 and 21, owners 53 and 228 collect terminal occupied positions, averaging over the six choices of probe centre. Owner 57 at face 9 participates only in the isolated-probe test. The developed position unit is one face pitch. The full Level 4 wiring has release 20261203-electric-seams-v1 and manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. Enrollment, coherent preparations, separate copies, the c5 vacuum and exchange timing are supplied. The calculation predicts means.

1. Prepare both bodies on the same blank. Compare two signs of the source exit amplitudes, initially all positive (lower work) or all negative (higher work). The probe has all positive signs. Charge, initial populations and field energy are unchanged. On matched copies the sum of odd swap probabilities and load costs gives the [work difference](../README.md#the-common-energy-measurement).
2. Release **all** matter contacts together for exchange exposure $a$. Let the field evolve freely for $n$ steps with stocks held, then release all contacts together for exposure $b$. The unit-gap hand measures exchange exposure. A local observer counts c3 field records. No proper-time conversion or autonomous cadence is inferred.
3. Measure inward displacement from probe-region occupancies. Extend the four-position centroid by using positions relative to each centre out to four hops and zero outside. All relevant terms are inside this region. Keep all terminal outcomes. Read the coefficient $C_n$ of $a^2b$ in the higher-minus-lower source contrast, equivalently half the mixed third derivative at zero. It is the limit of the difference between the two initial inward velocities of the second window divided by $a^2$. The earlier powers cancel. This is a response coefficient, **not a finite-exposure shift**. Sampling and finite-exposure errors of a physical measurement have not been bounded.

| Receiving face | First field record | $C_n$ there | $C_{12}$ | $C_{24}$ | Equal-work control at 12 |
|---|---:|---:|---:|---:|---:|
| 43 | 4 | $2.2852\,10^{-14}$ | $1.1994\,10^{-9}$ | $4.3741\,10^{-9}$ | $-3.2758\,10^{-6}$ |
| 21 | 6 | $4.5625\,10^{-17}$ | $1.0333\,10^{-10}$ | $6.6411\,10^{-10}$ | $-7.4033\,10^{-8}$ |

The control compares the negative of $(+,+,+,-,-,-)$ with that pattern in the listed source edge order. Both have the same exchange work. The alternating pattern and its reversal give a numerical null below $10^{-16}$. We tried both patterns. The table illustrates a scan of all 49 waits from 0 through 48. Inverting the whole probe phase reverses each coefficient. The launch centroid also responds to internal polarization as in [the recoil test](../README.md#deriving-the-signed-acceleration). The isolated binding bound for an uninterrupted material exposure does not imply binding for repeated field steps.

## The retarded comparison

For a directed edge $e$ let $E_k(e)$ be the mean electric response at record $k$ to an initial unit electric write on $e$ with zero magnetic write. The actual colour writes are negative units on both bodies, so their products have positive sign. Use matched copies, and define
$$
 T_n e=\sum_{k=0}^{n-1} E_k(e),\qquad
 P_v=\frac{v^\top T_n v}{108},\qquad X_{vu}=\frac{v^\top T_n u}{54}
$$
for probe exit $v$ and source exit $u$. A letter for an oriented bond also denotes its signed unit vector. The first two quantities depend on $n$ even when its subscript is suppressed.

For the [registered quantization](../../../../row_02/dressed_charge/ECHO.md), write $D_{vj}$ for the signed mode rows of the [one-body test](../../README.md#predicting-a-displacement-from-two-paths) and $P_L$ for the gradient projection. The electric recurrence gives
$$
 v^\top T_n u=n v^\top P_L u+
 3\sum_j D_{vj} D_{uj}\sin(n\theta_j),\qquad
 F_v=\exp\!\left[\sum_j D_{vj}^2(\cos n\theta_j-1)/36\right].
$$
In each mode the electric impulse response is $\cos((k+1/2)\theta)/\cos(\theta/2)$, whose sum is $\sin(n\theta)/\sin\theta$. The transverse projection has weights $\Omega_jD_{vj}D_{uj}$ with $\Omega_j=3\sin\theta_j$. The code checks both phase formulas against direct c2 steps.

For the probe's one exit compare its write **before** the field interval with that write **after** it. The late-bra, early-ket overlap is $F_v e^{-i(P_v+X_{vu})}$ given the source write $u$, with $X_{v0}=0$. The static phase difference is $n(v^\top P_L v+2v^\top P_Lu)/108$ from the longitudinal squared norm. The bare star gradients vanish on all exits. The radiative phase is $\sum_j(D_{vj}^2+2D_{vj}D_{uj})\sin(n\theta_j)/36$, by commuting the early displacement through the opposite late displacement. These phases use the same c4 convention without an extra linear term as in the [timing calculation](../../band_drift/LIMIT.md#one-field-step-between-exchanges).

Write $d_v$ for the outward projection of the exit displacement. With the source absent and $a=0$, the inward velocity when the second window opens is
$$
 v_n=\frac{\eta}{4 Z}\sum_v d_v F_v\sin P_v .
$$
Indeed each exit couples to the central word by $-1/2$, and the centroid changes by $d_v/4$. The exchange work difference of the two probe signs at that opening is $2\eta\sum_v F_v\cos P_v/Z$.

For the source switch let $s_u$ be its signs in the subtracted arm. Tracing over source words at the start of the field interval gives no switch contrast at orders zero or one. In any interference between the bare source and one exit, at first order the swapped field agrees exactly with the other branch for that final word, and the amplitude is imaginary. At second order there are no two off-diagonal swaps connecting them, by the absence of triangles and the distinct labels. The two diagonal insertions give the exit probability difference $g\eta s_u a^2/Z$ and its negative at the bare source. For example the signed difference of the $|H\psi|^2$ terms is $2\eta s_u H_{uu}/Z$, and the second-order amplitude terms subtract $\eta s_u(H_{uu}+H_{00})/Z$. The [rational enumeration](test_motion.py) checks all one- and two-exchange outputs. The two neighbourhoods are disjoint at these orders. Probe operations during the first window commute with these source operations and multiply only the vanishing lower-order contrasts. Thus
$$
 C_n=\frac{g\eta^2}{4Z^2}\sum_v d_v F_v
 \sum_u s_u\,[\sin(P_v+X_{vu})-\sin P_v].
$$
The receipt averages this over the six centres. For the energy switch, $\sum_u u$ is a gradient supported on the boundary of the source star. Therefore $\sum_u X_{vu}=0$ at every remote exit for every wait. The response **linear** in the incident field cancels. What remains starts at $-\sin P_v\sum_u X_{vu}^2/2$. The equal-work control need not cancel the linear signal.

**Exact onset and sign.** The [independent integer test](test_motion.py) computes $Q_n=45^{n-1}T_n$ from $Q_0=0$, $Q_1=I$ and
$$
 Q_{n+1}=(90I-C(5A^{-1})C^\top)Q_n-45^2 Q_{n-1}.
$$
Here $C$ is seam-by-face incidence, and $5A^{-1}$ has diagonal entries 5 and 6. Until the first records in the table all source-to-probe entries vanish. At onset exactly two of the 36 probe exits have nonzero cross entries. Both point inward with $d_v=-1/\sqrt{12}$. On either exit the six cross numerators consist of $+q,-q$ and four zeroes. The pair $(q,v^\top Q_n v)$ equals $(250,243500)$ on 43 and $(18750,715200000)$ on 21. Hence the sine difference sum is $2\sin P_v[\cos(q/(54\cdot45^{n-1}))-1]<0$. Since every $F_v>0$, the inward sign is exact even for the smaller signal.

## Why the isolated short-wait effect is inward

At one field step $T_1=I$, hence $P_v=1/108$ everywhere, even though the longitudinal and radiative contributions separately depend on the chart. With $M$ the usual area-weighted face stiffness and $p_v$ the signed two-face difference at a regular edge,
$$
 -648\log F_v=p_v^\top M^{-1/2}(1-M/36)^{-1/2}p_v.
$$
The factor $1-\cos\theta=\lambda/18$ removes the infrared term responsible for the charged packet's inverse square.

Use the [closed mesh limit](../../mesh_limit/LIMIT.md) at radius $R$ and the [one-edge translation argument](../../band_drift/LIMIT.md#from-heat-bounds-to-individual-bond-slopes). For $M^{-1/2}$ use heat weight $t^{-1/2}/\sqrt\pi$ instead of $t^{1/2}/\Gamma(3/2)$. The order-two mixed difference and its one-step translation converge after multiplication by $R^3,R^4$ respectively. Indeed the short-time bound integrates with order $j$ to $O(R^{-1-j})$ for $m>j+1$ and the long-time bound gives the same order. For the analytic remainder factor out one $M$, giving two additional differences in the regular patch. The Taylor-tail estimate of the mesh proof leaves $O(R^{-5})$ already before translating. This retains the full flat visibility $T=0.99864867$.

The cone correction to the inverse square root kernel is obtained by applying $-(3/2)\Delta$ to the [cone image kernel](../../cone/README.md#the-smooth-correction). For an image rotation $O$ the resulting kernel is $3G/(2|x-Oy|)$ with $G=(\sqrt3/2)/(2\pi(3/2)^{3/2})$. As in that proof, integration by parts moves angular derivatives to the image distance. At coincident radius $R$, with $s=\cosh(u/2)$, the mixed radial and transverse derivatives of the reciprocal distance are $(1+s^2,s^2-2)/(8R^3s^3)$. The dual edge is perpendicular to the hop. Put $A=\int W(u,0)/s\,du$ and $B=\int W(u,0)/s^3\,du$, with the same five-sector weight over $u>0$. The limiting visibility correction and the limit of its translated slope are given by the function and derivative of
$$
 -\frac{M_0}{|x|^3}\,[A+B-3B(\hat v\cdot\hat x)^2],
 \qquad M_0=\frac{3GT}{16\cdot648}.
$$
Averaging the six launch centres cancels the orientation constants. The [same star contraction](../README.md#independent-minimum-dressings-retain-an-inverse-square) uses the radial cosine moments $1/2,3/8$. It gives
$$
 \lim R^4 v_1=\frac{\eta}{4Z}\sin(1/108) M_0(3A-9B/4)
 \simeq 3.07658\,10^{-10}>0 .
$$
The work gap falls below its planar value by $7.91071\,10^{-7}/R^3+o(R^{-3})$. The angular integral check uses the unexpanded kernel on the actual edge pairs at $R=100$. The Level 4 values of $R^4 v_1$ are $6.32,4.12,2.98$ times $10^{-10}$ at faces 9, 43 and 21. No finite-mesh convergence rate is imposed.

## Any fixed number of field steps

The [compact swap argument](../README.md#why-compact-swaps-remove-the-leading-term) extends to a fixed finite number of intervening field steps for this isolated probe. Keep all exchange exposures fixed. Expand the histories and move the displacements to the final field time. In each pair of histories with one terminal material word, let $J_j$ be the signed difference of their electric writes at field time $j$, including preparation. Their total is a compact circulation for paths contained in the regular patch. The real suppression exponent uses the c5 quadratic form with each pair $J_j,J_k$ multiplied in mode space by $\cos((j-k)\theta)$. Splitting off one leaves the ordinary compact circulation term, plus terms with an extra factor of $M$ because every $\cos(l\theta)-1$ for fixed integer $l$ is a polynomial in $M$ vanishing at zero. The same mixed difference bounds as for $v_1$ therefore give $O(R^{-3})$ times a polynomial in path length for the difference from plane.

The relative phase is local at fixed field times. To see this, order the forward and backward writes on the two legs of the overlap. Each bilinear commutator phase for writes separated by $l$ steps uses the transverse sine kernel above. The longitudinal part supplies $l P_L$ by expanding the squared cumulative static charge on each interval. Equivalently in the longitudinal sector a translation $u$ at time $j$ in the interaction picture multiplies a field momentum $p$ by the phase $\exp[ij(2p^\top P_Lu+u^\top P_Lu)/108]$ as it shifts it by $P_Lu$. Commuting two translations thus gives precisely the missing longitudinal bilinear term. The net longitudinal translation of the pair vanishes. Any term linear in the starting gradient field is also local for this bare star. Together the bilinears involve only $T_l$, a finite-range c2 propagation sum. They agree exactly on the plane for histories within the patch by more than the fixed number of steps. The [same factorial tail bound](../README.md#why-compact-swaps-remove-the-leading-term) now gives an $O(R^{-3})$ bound for cone-minus-plane position at fixed exposure and fixed field waits. This bound need not hold for a wait growing with range.

## Many weak releases on the same chart

Insert one c2 advance between successive exposures $\tau/N$, with fixed total exchange exposure. The [phase averaging theorem](../../band_drift/LIMIT.md#why-detuning-blocks-a-weak-hop) applies to eight stocks as well. Their exchange generator is bounded at fixed inventory. In the limit $N\to\infty$ it preserves every field phase, and the final position reader commutes with that phase. Two words with different rational longitudinal energies cannot share a phase at any photon numbers by the algebraic-angle argument there.

In the initial superposition a source sign reversal changes only cross terms from the bare source to one of its exits. Allow *different* probe exits $v,w$ on the two sides, including a zero write. With $R_u=u^\top P_Lu$ the difference of longitudinal squared norms is
$$
 R_u+R_v+2v^\top P_Lu-R_w .
$$
The [integer certificate](gap.py) proves its absolute value exceeds $0.000325$ on all $12\cdot6\cdot7^2$ pairs. Ground one owner, solve the unit dipoles approximately and round the potentials with denominator $2^{46}$. For an integer residual $r$ the error of any edge evaluation is at most $\|r\|_1/2^{46}$. By reciprocity this pairs $r$ with the grounded exact potential of a unit dipole on that edge. Its range is at most one by the direct bond and the maximum principle. Subtract five times the largest bound to cover the displayed sum. This also checks the potentially close exchange of one excitation between source and probe.

Thus **every position contrast of either phase reversal vanishes in this weak-release limit**. This is a statement on Level 4 at fixed $\tau$. It makes no assertion for different exposure scalings or a recurrent wait calibrated to restore static phases. The transient signal does not show an inverse-square pull or a common gravitational coupling. OW-26 remains open.

## Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.field_release
python -B -m "$pkg.motion" --verify
python -B -m "$pkg.gap"
python -B -m "$pkg.slope"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/composite/field_release
~~~

The replay checks seven significant digits against the committed predictions. The phase separations and signed source history counts use integer or rational checks. The velocity table uses double precision and is not an interval enclosure.
