# What can a Thread observer infer about depth?

**Two independently recorded quantities agree on both settled L3
spheres.** The transfers predict the longitudinal part of the next
electric readings at unit gain. On the longer history these readings
exclude one fixed sampling radius in a particular ball model. A
description entirely on the contact surface still gives the same
predictions as integrating over the whole ball.

[Plan](PLAN.md) · [Measurements](project.py) · [Bounds](radius.py) ·
[All pairs](limits.json) · [Changing the geometry](WARPED.md) ·
[Moving source](LIGHT.md) · [Light cones and gravity](CONES.md) ·
[Timing the vacancy](TIME.md) · [Two home clocks](RADAR.md) · [Replay](REPLAY.md)

## 1 · What was actually recorded?

Both histories use [ordinary Thread](../law.py) with 1,280 homes.
The [full runs](../REPLAY.md) start at random, repair to consent
and deliver the active history to each receiver. The table counts
local writes. We can read either delivery at seal.

| Start | Active writes | Seal at 0 | Seal at 1279 | Disjoint pairs used |
|---|---:|---:|---:|---:|
| 1503001 | 272 | 320 | 316 | 135 |
| 1513001 | 4,518 | 4,566 | 4,562 | 2,258 |

A cut $t$ is the close of active write $t$ at its origins. Use all
closes with a following opening. The origin reference interval is
$\pi/(6\log 3)$. Reading equal labels as an instantaneous angular
profile is a supplied synchronization. The two receivers check one
set of reports. This is an archive analysis following the earlier
hand experiments. No long integration of the hand or link equations
enters.

Orient each edge with plus at the lower address. Let $D$ be that
home-by-edge incidence, $q$ the last load in each home's words
minus one, and $Y_t$ the average of the two **next opening**
meters on each edge. The stipulated central electric component $E$
starts at zero. Its update adds the lower-end gain on each edge and
a loop circulation whose divergence vanishes. Thus

$$
 D E_t=q_t-q_0,\qquad Y_t=E_t+\epsilon_t.
$$

The left side of the experimental comparison comes from opening
meters. The right side comes from comparison words. Neither side
uses the simulator's electric array. The first equality is built
into this [field update](../../unison_shuttle/law.py). Its agreement
with the meters checks this reading and its calibration.

The two independent opening errors each have variance six. Under
the specified Gaussian instrument their average has variance three
and is independent of their difference. [The turns](../../unison_loom/law.py)
and winners use the difference. Later appointments use the previous
closing reading, with separate noise. Fix initial loads, ballots,
opening differences and closing errors. Inductively the path,
central field and stopping decision are then fixed without the
opening average errors. This justifies conditioning on the realized
path and settlement under the ideal instrument. The test does not
condition on arbitrary other functions of the tested averages.
Alternative responses below require the same conditional noise law.

## 2a · Which response is distinguishable?

For each orthonormal nonconstant eigenmode $v$ of $DD^\top$ with
eigenvalue $\lambda$, measure and predict

$$
 y_t=Y_t^\top D^\top v/\sqrt{\lambda},\qquad
 p_t=(q_t-q_0)^\top v/\sqrt{\lambda}.
$$

The edge directions are orthonormal. The noise covariance in this
basis is $3I$. For a candidate interior give the angular operator
eigenvalue $\nu(\nu+1)=2\lambda/\lambda_1$, with first positive
$\lambda_1\simeq0.01132205$. This is a finite angular calibration.
Its degrees are generally noninteger. A smooth round sky is a
different model tested [separately](LIGHT.md).

Try a regular quasistatic source-free interior with boundary normal
flux proportional to the recorded charge change, referenced to the
opening. The constant mode is absent by conservation. In a flat ball
of radius $R$ the regular potential goes as $s^\nu$, $s=r/R$.
The tangential field scales as $s^{\nu-1}$. A radial side contributes
a factor $s$ in its area element. Dividing by the boundary normal
derivative and taking the angular divergence gives the normalized
side flux per $ds$ relative to the surface prediction,

$$
 m_\nu(s)=(\nu+1)s^\nu,\qquad \int_0^1 m_\nu(s)\,ds=1 .
$$

Equivalently, integrate $(\mu w^2 f')'=\nu(\nu+1)\mu f$ from a
regular centre with zero inner flux. In spatial metric
$dr^2+w^2d\Omega^2$ with positive isotropic coefficient $\mu$,
the total angular contribution equals the outer normal flux for
every such radial solution. Thus **the integrated measurement loses
the depth profile** even when this geometry changes.

Allow any positive measure on radii, varying by cut and common to
all modes at that cut. Its total can absorb an arbitrary gain.
An arbitrary static offset per edge is added after this gain.
For fixed radius the expected mode reading, apart from the offset,
is $g_t m_\nu(s)p_t$. Test whether one radius suffices throughout.

## 2b · How to test a common radius despite unknown gain

Pair first-half and last-half cuts in order, omitting the middle
cut. In each repeated eigenspace set
$r=\Pi_{(p_t+p_u)^\perp}(p_t-p_u)$, taking the whole difference
when the sum vanishes. Then $r\cdot p_t=-r\cdot p_u=\|r\|^2/2$.
Offsets cancel and both gains contribute with the same sign.
Omit singletons. Group eigenvalues at separation $10^{-9}$.
The observed within-group widths are below $2\times10^{-14}$.

Band boundaries in $\nu$ are 1.5, 2.5, 4.5, 8.5 and 16.5.
For a band put $P=\sum\|r\|^2$ and $z=\sum r\cdot(y_t-y_u)$.
Then $z/P$ has variance $6/P$. For each pair of bands take the
same weighted mean across time pairs in both bands, with weights
proportional to $(1/P_i+1/P_j)^{-1}$. Skip pairs with either power
at most $10^{-12}$.

At one time pair and radius the high-to-low ratio is the quotient
of the two band averages of $m_\nu$ weighted by $\|r\|^2$. Its log
derivative in $\log s$ is positive because every exponent in the
numerator exceeds every exponent in the denominator. The aggregate
ratio is an average of these ratios with positive weights proportional
to each low response. Invert the maximum and minimum over time pairs
to bound the extreme contributing radii across the history.

Use four standard errors and $10^{-7}$ numerical allowance per
mean. For these 60 two-sided intervals the conditional Gaussian
union bound is $120\Phi(-4)<0.00381$. This is a fixed-test bound.
It does not cover exploration across different decoders. Independent
incidence constructions, eigensolvers and projections give the same
decisions. The [controls](test_radius.py) include point detectors,
distributed response and static offsets.

| Start | Gains compatible with 1 and excluding 0 | Largest radius at least | Smallest radius at most | Minimum span |
|---|---:|---:|---:|---:|
| 1503001 | 30/30 | 0.90555 | 0.92335 | 0 |
| 1513001 | 30/30 | 0.91414 | 0.85174 | 0.06241 |

Values are conservative fractions of the assumed ball radius.
On 1513001 bands 5 and 6 give the outer bound and 1 and 4 the
inner. With only $\nu<8.5$ neither history requires a spread.
[Three further geometry classes](WARPED.md) retain a conditional
separation on 1513001. The data allow one moving layer, time-varying
calibration outside this class and the original surface model.
These results determine no physical depth, expanding volume or
gravitational coupling.
