# Equal-volume geodesic balls from two disjoint terminal comparisons

**2a · Yes for the metric on the reports.** A second independent fork supplies an axial distance while the first supplies two transverse directions. Increasing the first terminal frequency from $1/4$ to $3/10$ contracts the boundary of a unit geodesic ball from 12.1071131 to 12.0872879 at the same volume 4.0965878. The comparison fixes volume before computing the area. Its leading contraction is fourth order in radius.

**2b · The physical test.** The measured variables are probability laws of terminal records. To interpret their geometry as proper spatial geometry requires a length calibration. At leading order one must also check how the transverse rate changes *away* from the central cut. Equal on-axis rates and identical radial rulers allow opposite curvature responses. An explicit comparison below separates them.

[Plan](PLAN.md) · [Calculation](balls.py) · [Intervals, simulated counts and archive names](matched.json) · [Independent checks](test_balls.py)

## The independent readings

[Relay records](../relay/PLAN.md), Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Use the first two disjoint groups with separated homes in each of the four fitted charts.

| Fork | A | B | C | D | Archived location |
|---|---:|---:|---:|---:|---|
| 2 | 1364010434 | 1364010257 | 1364010446 | 1364010268 | C |
| 4 | 1365571744 | 1365572496 | 1365571747 | 1365572576 | D |

Condition on the specified earlier inputs. In each group A and B meet and then each has one local comparison left. A meets C, B meets D, ending both histories in each pair. The registered six comparisons together give all 16 location pairs at probability $1/16$ and zero electric change. The archive supplies one example. The variations below are **selected ensembles** of fresh outcomes. No change to the fair rule or to the initial journals enters.

At fixed source fraction $p=P(D)$ put $q=1-p$. Resolve the first location with probabilities $(qy_A,qy_B,qy_C,p)$, $\sum y_i=1$. In the second group keep only the terminal D indicator of probability $z$. Use independent selections. Per complete report the eight probabilities give the Fisher line element

$$
ds_p^2=\frac{dz^2}{z(1-z)}+q\sum_i\frac{dy_i^2}{y_i}
      =du^2+a^2\,d\Omega^2,\qquad
u=2\arcsin\sqrt z,\quad a=2\sqrt q .
$$

The cross terms vanish since each independently normalized score has mean zero. The angles are the unit vector $(\sqrt{y_i})$. Losing the second indicator lowers rank to two. Counting exterior successes as the denominator removes the factor $q$ and with it the contraction. A radial rescaling constant on a transverse slice, depending only on axial position and preparation, is absorbed by axial arclength in this product model.

To read $q$ without the D tally, take exterior lotteries $(1/2,1/6,1/3)$ and $(1/6,1/2,1/3)$. Home A's frequency difference times three gives $q$. Compare B's opposite difference, then C and D on independent uniform-exterior copies. The second D indicator locates the axial slice. The [receipt](matched.json) gives $2^{40}$ simulated multinomial trials per bank on three preparations and three slices. With independent trials the simultaneous bound on 63 tested proportions is $4/\sqrt N+10^{-14}$ with tail at most $126e^{-32}$ before rounding. All checks pass. These are instrument tests on selected record laws.

## Fix the three-volume first

Take the geodesic ball about $y_i=1/3,z=1/4$. For $1/5\le p\le3/10$, radius $L\le1.02$ stays inside the smooth chart since both $\pi/3$ and $2\sqrt{0.7}\arcsin(1/\sqrt3)$ exceed 1.02. Section at axial offset $t$ gives a spherical cap of intrinsic radius $\sqrt{L^2-t^2}$. Thus, with $K=1/a^2$ and $x=KL^2$,

$$
V=4\pi a^2\int_0^L[1-\cos(\sqrt{L^2-t^2}/a)]\,dt
 =4\pi L^3 f(x),\qquad A=\partial_L V=4\pi L^2 g(x).
$$

Here $f=\sum_{n\ge0}(-1)^n c_nx^n$, $c_0=1/3$, $c_{n+1}=c_n/[(2n+3)(2n+5)]$, and $g=3f+2xf'$. These follow by integrating the cosine series. For $0\le x\le1/2$ the series and derivatives alternate with decreasing terms. The replay brackets the matched radius to $10^{-12}$ by rational volume comparisons alone, then checks the area by separate cap quadrature.

| Reference radius | Matched radius at $p=3/10$ | $A$ at $p=1/4$ | Matched $A$ at $p=3/10$ | $(\partial_p A)_V$ at $1/4$ |
|---:|---:|---:|---:|---:|
| 0.25 | 0.25000828 | 0.78358163 | 0.78350374 | −0.00145380 |
| 0.50 | 0.50006646 | 3.11260063 | 3.11135590 | −0.02323022 |
| 1.00 | 1.00053959 | 12.10711305 | 12.08728790 | −0.36976207 |

Put $b=-f'$, $c=-g'$. Implicit differentiation at fixed $V$ gives
$$
\partial_p L=K'L^3 b/g,\qquad
(\partial_p A)_V=-4\pi K'L^4 [c-2b(1-xc/g)] .
$$
For $x\le1/2$, $17/18\le g\le1$, $1/45-1/1575\le b\le1/45$, $1/9-1/225\le c\le1/9$. Hence the bracket lies between $14/225$ and $0.071$ and tends to $1/15$. Contraction follows independently of an entropy identity.

At the uniform reference $K'=4/9$. The leading term $-(4\pi L^4/15)(4/9)$ has the form of [`fixedVolumeAreaCoefficient`](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L56). Here $K$ is half the scalar curvature of the product metric. The mixed sectional curvatures vanish. Mapping this coefficient to the spacetime tensor needs the physical metric, slicing and reference premises of [`residual_identity`](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L135).

**The entire exterior aperture is a different surface.** Its area $2\pi q$ has slope $-2\pi$. Using its coefficient $\eta=\ln(3)/(2\pi)$ and the binary entropy derivative $\ln3$ for every matched ball would require this same slope at each radius. The table and the fourth-order law exclude that assignment. A regional entropy reading for these particular balls remains open.

## One additional physical comparison

Within a local warped metric $du^2+R_p(u)^2 d\Omega^2$, take $u=0$ at the central slice and $R_{1/4}$ constant $a_0=\sqrt3$. The two radial sectional curvatures are $-R''/R$ and the transverse one is $(1-R'^2)/R^2$. If $b(u)=\partial_p\log R_p(u)$ at reference, the slope of half the scalar curvature is

$$
\dot Z=-2[b(0)/a_0^2+b''(0)] .
$$

A matched angular separation on a proper ruler reads $b$ by its fractional slope. With reflection symmetry one extra offset suffices for the quadratic family
$$
R_p(u)=2\sqrt{1-p}\,[1+\alpha(p-1/4)u^2/2].
$$
Every member agrees at the central cut and on all axial ranges. For $\alpha=0,2/9,4/9$ the slopes $\dot Z$ are $4/9,0,-4/9$. At $h=0.5620698$ and $p=3/10$, the respective ratios $R_p(h)/R_p(0)$ are $1,1.0017551,1.0035102$. The two axial settings $z=3/52,27/52$ give $-h,+h$ about centre in Fisher arclength. The simulated **statistical** ratios lie in $[0.99996,1.00004]$. The alternatives concern the *mapping* to physical lengths and remain observationally equivalent until those lengths are calibrated.

For a general smooth response use the two offsets. If each measured $b$ errs by at most $e$ and $|b^{(4)}|\le M$, the central difference gives error at most $2(e/a_0^2+4e/h^2+Mh^2/12)$ on $\dot Z$. This specifies the missing measurement without assuming its answer.

Opening coordinates alone cannot supply it. In the two chosen examples the three exterior home markers are collinear in every fitted chart. Of the 482 recorded forks, 18 have a noncollinear exterior triangle in every chart, 108 in at least one. No four markers span a tetrahedron in any chart. The coordinates stay fixed under terminal reweighting. These facts distinguish the chart of named homes from the metric of distinguishable probability laws.

## Replay

From the RER root run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.iso.balls
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/iso
```
