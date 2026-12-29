# How could one clock survey a spherical shell's volume?

Observer 0 sends a light pulse and two tagged probes to the same stationary mirror. It records their prompt returns on its own calibrated clock. Identical launches to the nearer and farther mirrors give a band's one-way flight lengths: subtract the near return duration from the far one, then multiply by half the calibrated light speed. Call the light reading $X$ and the others $T_α,T_β$. The common inner path, reflection delays, stationarity and radial propagation must be checked. A separately calibrated transverse optical survey gives the area $B$ of the round shell in 0's optical length units. Counting available exit doors does not establish this area.

In a static spherical reconstruction write $x$ for 0's optical radial length and $n$ for the proper clock rate of a resting station divided by 0's. Then $dℓ=n\,dx$, proper area is $B n^2$, and proper volume is $V=\int B n^3\,dx$. This uses the static optical metric and the independently surveyed angular scale. It uses no mass, gravitational strength or assumed source profile. [Static optical geometry, §4.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5255571/)

## What the three flight times can measure

Write $z=n^2$ and $F_t(z)=(1-tz)^{-1/2}$. At 0, two independently calibrated launch speeds give $0<α<β<1$ with $t=1-v_{\rm launch}^2/c^2$. A freely coasting probe obeying the static dispersion law has local speed $c\sqrt{1-tz}$ and contributes $F_t(z)\,dx$ to $T_t$. If launched instead at a station with measured lapse $n_e$, use $t=(1-v_e^2/c^2)/n_e^2$ in 0's normalization. A common path, an unchanged speed calibration, and positive radial speed throughout are physical inputs. Passing the slower probe implies $n<1/\sqrt β$. The [existing flight-delay theorem](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FlightDelayCurvature.lean) bounds the affine length $Λ=\int z\,dx$ independently.

For any fixed comparison lapse $r>0$ with $s=r^2$ and $βs<1$, let $U=\sqrt{1-αs}$, $W=\sqrt{1-βs}$, $k=βU^3/(αW^3)$, and $D_α=α/(2U^3)$. The caller compares

$$
C=T_β-X/W-k(T_α-X/U),\qquad c_*=3β(β-α)/(8W^3).
$$

Every allowed profile satisfies $C\ge c_*\int(z-s)^2dx$. Zero forces $z=s$ on every portion of positive optical length. The fast reading also gives
$$
0\le T_α-X/U-D_α(Λ-sX)\le αC/[k(β-α)] .
$$

Both bounds are exact at constant comparison lapse. For the algebra put $u=\sqrt{1-tz}$, $v=\sqrt{1-ts}$ and $J(u,v)=(u+2v)/[u(u+v)^2]$. Subtracting the reference and its tangent from $F_t(z)$ gives $t^2(z-s)^2J(u,v)/(2v^3)$. The slow pair has smaller speeds, so its $J$ is at least the fast pair's $J$, which is at least $J(1,1)=3/4$. Subtract the two residuals with gain $k$. This works on both sides of $s$. [Finite identities and bounds](Volume.lean)

## Bracketing the volume

Let $[L,H]$ enclose $Λ$, with $L\ge0$. Suppose the independently surveyed optical area lies in $[B_-,B_+]$ throughout a cell. Set $Y=\int n^3 dx$. A conservative enclosure even far from the comparison lapse is
$$
L^{3/2}/\sqrt X\le Y\le H/\sqrt β,\qquad B_-Y_{\rm lo}\le V\le B_+Y_{\rm hi}.
$$
For varying known positive lower area $B_-(x)$ the sharper lower bound is $V\ge L^{3/2}/\sqrt{\int B_-^{-2}dx}$. It is attained by $n$ proportional to $1/B_-$ when no other constraints are imposed. Close to the reference, intersect the first interval with
$$
(3rL-r^3X)/2\le Y\le (3rH-r^3X)/2 + C/(2r c_*).
$$
Indeed $0\le n^3-(3rn^2-r^3)/2=(n-r)^2(n+r/2)\le(z-s)^2/(2r)$. Apply these bounds **before** combining cells, arms or bystander backgrounds. Subtract the endpoints of the resulting volume intervals for matched markers and propagate the measured boundary area errors in the [corrected volume test](../WINDOWS.md). With uncertain inputs retain all compatible launch parameters and use outer bounds on every timing, area and difference. A negative *upper* bound on $C$ rejects the path and clock hypotheses.

In a synthetic weak profile the caller's interval is [1.02907, 1.03408] for actual volume 1.030905 in calibrated volume units. An exactly uniform clock profile and a nonuniform one can have identical light and affine lengths: the two-speed contrast is zero on the former and positive on the latter. These controls use rational outward bounds for every square root. Run `python3 -ISB check.py`. The counted donor experiment supplies the [entropy and source records](../../regional_algebra/stock/README.md). These optical areas, independently calibrated speeds and matched prompt returns on its preparations remain to be measured.
