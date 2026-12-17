# Four tangent planes suffice at one shared event

[Bearings and access](BEARINGS.md) · [Formal uniqueness](Four.lean) · [Ten readings](four.py) · [Numerical check](four.json) · [Three-radius proof](OVERLAP.md)

**2b.** The spherical and stationary ansatz in the three-radius proof can be removed if the observers can do a stronger comparison. Require the four surveys to cross the **same identified event**, in one calibrated local chart, and measure the full quadratic form of intrinsic tangent lengths on each plane. Clock origins must be fixed by matching events to the local D record. Choosing separate origins to make four plotted centres coincide would not establish this. The current simulations implement the [comparison rules](BEARINGS.md). They do not establish the physical coincidence.

## What to measure

At a shared event write $Y=|u|^2$, $h=dT$, $z=u\cdot du$, $du=(x,y,z/\sqrt Y)$ with the third axis pointing toward $u$. A survey of squared radius $X_i$ has pole $t_i$ from [the clock ratio](OVERLAP.md), $X_i<Y<t_i$. The angular and clock rules determine the tilt
$$
 h=\pm a_i z,\quad
 a_i=\frac{\sqrt{t_i-X_i}}{(t_i-Y)\sqrt{Y-X_i}} .
$$
Its [intrinsic chord](CHORD.md) gives the length squared
$$
 P_i(du)=|du|^2-\frac{z^2}{Y-X_i}.
$$
Indeed $M^{-2}=I-ww^t/\gamma^2$, and $w\cdot du=\pm\gamma z/\sqrt{Y-X_i}$ follows by differentiating $u^tM^{-2}u=X_i$. Varying azimuth changes the remaining plane constraint at the same slope. Independent chords along two directions and their sum determine the entire restriction by polarization. An area determinant alone would not suffice.

Use the inner and outer rims, with positive slopes $a,b$ and azimuth coefficients $k,m$. Take three planes of the inner rim and one of the outer,
$$
 (h=az,\ x=kz),\quad(h=az,\ y=kz),\quad
 (h=-az,\ x+y=lz),\quad(h=bz,\ x=mz).
$$
Here $l=\sqrt2 k$ in the [specified implementation](BEARINGS.md). The argument permits arbitrary real $k,l,m$.

## Proof with no symmetry assumption

Let $Q$ be any homogeneous real quadratic form on the four chart differentials agreeing with the measurements. On the graph $h=az$ the quadratic $Q-P_1$ vanishes on the first two planes. It is therefore a constant times $(x-kz)(y-kz)$. The third plane with $z=0$ contains $(h,z,x,y)=(0,0,1,-1)$, so the constant vanishes. Thus $Q=P_1$ throughout that graph. If $b=a$, the fourth plane would force $P_1=P_3$ for nonzero $z$ there, contradicting the distinct radii.

Now choose $B,f$ solving $B-fa_i^2=-1/(Y-X_i)$ for $i=1,3$. Since $a,b$ are positive and unequal this is possible and $f\ne0$. The candidate
$$
 Q_*=|du|^2+B z^2-fh^2
$$
matches all four planes. The residual vanishes on the entire first graph and so factors as $(h-az)L$ with $L$ linear. On the last two planes the first factor is nonzero for $z\ne0$, so $L$ vanishes on both planes. They intersect only at zero since $b\ne-a$ and their transverse lines differ. They span four-space. Hence $L=0$. In particular no untested shift, anisotropy or mixed transverse term survives.

One **held** tangent of the middle rim with $z\ne0$ checks its equation. Together the three give precisely (1) of [the overlap proof](OVERLAP.md). Repeating at three shared depths forces one common pole $C$. The algebraic convexity proof uses the affine left side and positive denominators. Even before checking the signature it requires only $f\ne0$. The recovered $f=C-Y$ is positive. No stationary ansatz was used. To infer spacetime curvature one must repeat the matching throughout an open neighborhood, keeping one common scale and clock. A separate value of $C$ at each event would not suffice.

## Finite cost and conditioning

[Lean](Four.lean) `ten` lists ten explicit length evaluations whose differences determine all ten entries. With unrestricted symmetric forms this is minimal for scalar linear evaluations. A plane supplies at most three independent numbers, so four planes are minimal for this class. The held tangent tests compatibility beyond determining a quadratic form.

[The numerical check](four.json) uses ideal chord lengths and directions, then repeats with slopes estimated from the calibrated XY records. It is a calculation under the correspondence, not a second set of independent coincidences. The ten ideal equations recover the matrix $\operatorname{diag}(-(1-Y),1/[Y(1-Y)],1,1)$ in $(h,z,x,y)$, with absolute held residual below $3\times10^{-14}$. Even in this small model the inversion is poorly conditioned. With unit coordinate tangents, the maximum absolute row sum of the inverse at $Y=7/8$ is about 613,345. Three directions 60 degrees apart in each of the same four planes reduce the least-squares value to 48,924. Taking both time signs and three azimuths 120 degrees apart on both rims reduces it to 9,473. These constants multiply **absolute errors of the normalized length squares**, holding the design fixed. Use the [independent tilt intervals](STABILITY.md) when direction errors matter. The exact minimal proof is a poor prescription for a noisy instrument.
