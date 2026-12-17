# Two spatial drops test an area contrast without filling in the cells

**2a · Records.** On [v5 World fork 204](ENCLOSING.md), compare the same
balanced centre and plus preparations on fresh copies, active changes
$(t,-t)$ or $(t,t)$ at $t=\pm1/16$. The AC relay counts visits before
the stop at 20 and uses a clock gate and angular admission including blanks.
Use its corrected response $H$ at stations 12, 14 and 18. No area or
entropy enters those three reports. The other reader uses just two
[enclosing banks](enclosing.json), $A=3/4,B=7/8$. These are simulated
follow-ups to the named opening, with supplied station assignment and
detectors. A station is a setting of the receiver.

**2b · Conditional prediction.** In the spherical first variation put
$N=\sqrt{1-r^2}$, $Z=1/N$, $F=(2r^2-1)/(rN)$, and let $m$ be the change
of enclosed mass in reference units. The spatial identification is
$-dH=m\,dF$. For example with fractional angular scale change $h=NH$,
changing to fixed areal radius gives
$m=-r^2(rh+N^2 h')=-r^2N^3 H'$. The
[fixed-volume variation](../../research/holography/common/settled/scatter/CUTS.md)
gives $D_r=-r\,\delta A_r|_V/(8\pi a^2)$ and $Z(r)D_r=\int_0^r m\,dZ$.
Hence
$$
 I=\frac{Z(B)D_B-Z(A)D_A}{Z(B)-Z(A)}
   =\frac{\int_A^B m\,dZ}{Z(B)-Z(A)},\qquad dZ=r^3 dF .
$$
Everything below $A$ cancels, including the unresolved central bin. No
compact-support assumption is needed. In general $I$ is an average,
not a total.

## Three stations suffice with one sign on the density change

Let $l,u,v=\sin(i\pi/48)$ for $i=12,14,18$ respectively. The two drops
$s_{ij}=(H_i-H_j)/(F_j-F_i)$ average $m$ with $dF$.
For **either** monotonicity of $m$ on $[l,v]$,
$$
 \min(s_{lu},s_{uv})\le I\le\max(s_{lu},s_{uv}).
$$
Indeed $l<A<u<B<v$. For increasing $m$, moving the endpoints
of the uniform $F$ interval from $[l,u]$ to $[A,B]$ increases its mean,
and reweighting by increasing $r^3$ increases it further. For the upper
bound compare the normalized $dZ$ measure on $[A,B]$ with uniform
$dF$ on $[u,v]$. On the overlap the former density is larger since
$u^3(F(v)-F(u))>.731>Z(B)-Z(A)$. Its cumulative fraction is therefore
everywhere at least as large. For decreasing $m$ reverse both inequalities.
Equal drops force a monotone $m$ constant almost everywhere across
both cells. Even without monotonicity, a zero drop forces $m=0$ on its
interval if $m$ itself has one sign.

| Change | Two spatial drops, enclosing interval | Clock aperture prediction | Offset prediction |
|---|---:|---:|---:|
| Transfer | [−.07411,.07765] | [−.03125,.02953] | [−.03040,.03037] |
| Load | [.92208,1.07384] | [.96845,1.02922] | [1.21499,1.27577] |

The comparison hypothesis converts the active slope in bits to spatial
units by the long-survival grid factor $\sin(\pi/24)/(\pi/24)$, using
exchange price $\pi/4$ per calibrated opportunity. It tests this gain.
A common free multiplicative scale would evade the loading test. If
only the two separate route responses are monotone, apply the inequality
to load plus and minus transfer separately, then average. Even the
conservative upper bound $1.074+.078$ excludes the offset. No observation
here establishes the required sign, stationary metric, energy conversion
or physical lapse.

## Why positivity of enclosed mass alone fails

Take a unit exterior plateau on loading. On $(u,B),(B,v),(v,C),(C,s)$
with $C=15/16$, $s=\sin(20\pi/48)$, add respectively
$.327334,-.315186,1.437675,-.406779$ using the exact equations in
[the check](station_bound.py). The resulting $m$ stays positive. The
two successive pairs of increments integrate to zero against $dF$,
so every sampled depth is unchanged, even with the same outer stop.
To compare with [the finite station readings](station_input.json),
multiply both the unit plateau and all four increments by
$\sin(\pi/24)/(\pi/24)$. This preserves the cancellations and positivity.
Yet the additions integrate against $dZ$ to $(Z(r)-Z(A))/4$ at
$r=B,C$, precisely the offset in **all three** enclosing cuts including
the unchanged first one. Apply this change to both unit routes and it
also disappears on transfer. This is a signed density variation. For
unrestricted signed transfer a multiple of the same invisible variation
can hide a nonzero intercept behind zero drops.

An extra comparison that avoids the sign assumption would sample $H$
at both apertures and average it at random settings between them,
uniform in $r^3$. Integration by parts gives
$(Z(B)-Z(A)) I=A^3 H(A)-B^3 H(B)+(B^3-A^3)\mathbb E[H]$.
Such a survey goes beyond the finite ladder.

## Numerical check

Run `.venv/bin/python -B model/candidate_laws/reciprocal_seam_v5/openwave/row_26/station_bound.py`
from RER. The standalone projections use AC relay seed 202612171349,
SHA-256 `4616eea2c4d544985a37e23d84467b70c6154eeb2900e92d24b2fe841d666827`,
corrected H and outward rounded error per station. The script propagates
those supplied widths and the public blank-count and calibration bounds
from [the enclosing trial](ENCLOSING.md). The joint sampling failure
bound is below $3.4\,10^{-8}$ by addition. This concerns the calibrated
finite readers only. The scale conversion, long-window convention and
physical correspondence carry no sampling guarantee.
