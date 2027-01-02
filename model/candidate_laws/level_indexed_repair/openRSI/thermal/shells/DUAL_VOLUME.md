# Change one source and compare two cuts

**2a and 2b · OW-26 and OW-27 · conditional.** Observers 19 and 40 could distinguish the two [clock predictions](SWEEP.md#four-local-readings-distinguish-two-clocks-on-opening-1486) without releasing probes. Each would measure the entropy response with volume held fixed, then the volume response with area held fixed. The existing records test a proposed substitute for these readings.

## Which records distinguish the preparations?

Use opening 1486, command zero, first lap, comparing like priorities. Give 3 and 10 respectively 312 and 728 units in A and swap them in B. The [signed endpoint books](fronts.json.gz) agree through 132 receipts, the shorter length. The carried marks relative to clearance agree through 95. At receipt 96, 19 reads 97 in A and 94 in B. At the same local index 40 reads 92 and 95. This is the [local comparison](../PAST_93.md), before pooling the full payment pasts.

Give A probability p and B probability $1-p$. The entropy of either endpoint's marked prefix is zero through 95. At 96 its derivative with respect to p is $\log((1-p)/p)$, or $\log 3$ at $p=1/4$. Meanwhile the mean whole receipt counts have derivatives **−48 at 19 and +48 at 40**. Pairing these entropy slopes with these count slopes as the two responses below fails the sign test at 19, even with arbitrary positive gains. Reweighting A and B supplies a single mixture experiment. It supplies neither a perturbation about each preparation nor an independent measurement of either geometric constraint.

## Two readings per station

Use a smooth family of nested round regions in the observers' stationary reconstruction. Let area $A=4\pi R^2$ increase outwards and let V be proper volume on the rest slice. Write $dl=dR/F$, with $F>0$. Vary the same source by u on matched copies of one trial. At each station measure

$$
s=(\partial_u S_{\rm corr})_V,\qquad U=(\partial_u V)_A .
$$

In the first test move the boundary to keep V fixed. In the second keep its area fixed. Require the [fixed-volume balance](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1860-L1902) $s=-\eta(\partial_u A)_V$ with $\eta>0$ for the corrected matter entropy at each actual background and region. The small-ball theorem and the [displaced reference balls](../../../experiments/tidal_shape/DISPLACED.md) do not establish this for finite, possibly massive regions. No entropy law along changes of volume is required.

Since $dV=A\,dl$ at fixed u, $(\partial_V A)_u=2F/R$. Differentiating at fixed V gives $(\partial_u A)_V=-(2F/R)U$. Hence s and U must have the **same sign**, including simultaneous zeros. For nonzero U,

$$
J=s/U=2\eta F/R,\qquad
C=\left(\frac{J_{40,A}J_{19,B}}{J_{19,A}J_{40,B}}\right)^2.
$$

This is precisely the squared clock comparison in SWEEP if the stationary lapse is proportional to F and the radius ratio is unchanged. Constant gains at each station and a common scale per trial cancel, including such factors in $\eta$. Keep the same orientation and normalization of u in both readings. Independently bound the corrections, volume errors and linearization remainder. If each of the eight signed responses is within 1% of its true nonzero value, C changes by at most a factor $(101/99)^8$ either way. The [immediate pulse interpretation](PILOTS.md) then gives a measured C below 1.18. The square-root exposure interpretation gives one above 1.58. Counting messages cannot set a proper volume.

## Weighing the change without a model for the interior

Assume the [static spherical vacuum band](SWEEP.md) $F^2=1-2M/R-\lambda R^2$ throughout the variation. Hold $\lambda$ fixed under u within each trial. The two trials can have different $\lambda$. Write $\dot M=\partial_u M$. The response of a thin shell at fixed area follows by differentiating $dV/dA=R/(2F)$,

$$
D=\partial_u\log(dV/dA)\big|_A=\frac{\dot M}{RF^2},\qquad
\partial_R U=4\pi R\,\dot M/F^3 .
$$

For nonzero mass changes this gives a separate test $C=D_{19,A}D_{40,B}/(D_{40,A}D_{19,B})$. The unknown change inside the band drops out. This route needs a survey of thin shells. Computing D from the same fitted J would lose the independent check.

**Entropy route.** Alternatively measure s and its radial variation on nested regions. Set $x=R/R_{19}$ using independent area ratios, $\mu=M/R_{19}$, $L=\lambda R_{19}^2$, with the reference radius fixed under u. Differentiate $s=2\eta F U/R$ with one constant gain across the survey. Writing $s'=ds/dx$ gives

$$
s'+s/x=\mu(2s'/x+3s/x^2)+L x^2s'+k,\qquad k=8\pi\eta R_{19}\dot M.
$$

Three radii with a nonsingular coefficient matrix determine $\mu,L,k$. Require positive squared lapse throughout. Then each station's [shape ratio](SWEEP.md#inputs-and-inversion) is $d=\mu/(x F^2)$ and a fourth radius tests the fit. A varying $\lambda$ adds $4\pi\eta R_{19}^4\dot\lambda\,x^3$ on the right and needs another independent row.

Reserve the change of initial inward **areal** acceleration of a probe released from rest. At fixed radius and fixed $\lambda$ it must be $F^2D/R=\dot M/R^2$. Testing the strength requires an independent measurement of the same compact energy change and the exchange rate. For instance, the [first variation](../../../experiments/tidal_shape/DISPLACED.md#strength-from-the-monopole) predicts $4\eta\hbar\dot M=\dot E$ on its stated reference domain. Extending that identification to either preparation and verifying the exterior, rim corrections, volumes and station clocks remain open.

**Signed control.** In units $R_{19}=1$, use $R_{40}=2$. Synthetic $(\mu,L)$ are $(941/2800,71/2800)$ and $(3/16,1/16)$. The endpoint lapses are $(11/20,3/4)$ and $(3/4,3/4)$. Set $2\eta U(1)=k=+1$ and $-1$ respectively. Both s and U reverse sign. Both comparisons give $225/121$. The [exact replay](dual_volume.py) bounds the integral of $x/F^3$ by rectangles through $x=1,3/2,2$. It checks the determinant below $-4/5$ at all corners of the resulting response intervals. Each coefficient row is affine in that radius's s at fixed true parameters, so the bound holds throughout these intervals. This checks invertibility on the synthetic profiles. It gives no such guarantee for noisy derivative readings. Run `python3 -IBS dual_volume.py` here.
