# Can a measured direction resolve the two radial models?

**OW-27 · 2a.** Yes, as a direction in the existing World detector.
Previously stored sign counts bound the sine of the angle of one
setting relative to a measured reference between **.044 and .093**.
No unobserved component has to be set to zero. **2b.** The corresponding
[oblique test](../row_26/alternative.md) can tolerate 1% error on each
timing excess if both mirrors use the very same launch direction.
We still need to match that direction to the flight of the returned
signal. These counts do not show a bent ray.

[Preparation and earlier controls](README.md) · [Sign counts](readings.json)
· [Reproducible bounds](test_aim.py) · [Radial experiment](../row_26/PROMPT.md)

## Reuse the signs and keep the reference uncertainty

Use the [registered v5 fork](../../research/holography/common/settled/sky/sky.py)
on Level 202 job `20261216-v5-r13952-02` shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The A,C launch pair (1600534730, 1600534731) sends to D,B
(1600534782, 1600534777). Count from the shared launch to the two
terminal sign questions on independent copies, using the original
contact lists. The transfer and phase analyser are supplied. The
bank sizes below count admissions at D,B. The receipt also lists
failed attempts. These are follow-ups on the archived registration.

| Affected arm | Operation | Y negative | Z positive |
|---|---|---:|---:|
| Neither | Reference | 0 | 262676 |
| A | 0101 | 573 | 244758 |
| A | 01 on one quarter of trials | 2179 | 246770 |

Each sign has 524288 admissions. In 0101 the first pass visits
AB, BD, AB, BD before the signed comparison and return. The ideal
exchange mean is $15/16$. The two sampled means are .937798 and
.937244. The prediction at the ideal exchange mean
is $Y=480/481$, $Z=-31/481$. For the bound use the receiving
signs alone.

For either sign, invert the binomial bound $nD(\hat p\Vert p)\le20$
where $D$ is binary relative entropy. The chance of any missed
interval is below $4(12)e^{-20}<10^{-7}$ across both tails of both
signs and up to twelve settings. This includes choosing the setting
after seeing the earlier results. It assumes independent copies with
the stated stable detector.

The reference gives $Y_0>.99992$. The second row gives
$Y_1>.9968$, $Z_1<-.057$. The last row fails the same $Y_1$ test
despite a similar Z frequency. For either vector of sign means let
$\theta_i$ be its angle to the positive Y axis. Positivity of the
two-dimensional detector gives norm at most one, so
$\cos\theta_i\ge Y_i$ and $\sin\theta_i\ge |Z_i|$.
Write $s_i$ for the upper bound on $\sin\theta_i$ obtained from the
lower Y limit. The separation $\psi$ lies between the difference
and sum of the two angles. Their sum is acute. Thus

$$
 .044 < .057(.99992)-s_0 \le \sin\psi \le s_0+s_1 < .093.
$$

This is a bound on the direction of the **mean** admitted response.
A mixture of directions and a single ray need not propagate alike.

## A sharper margin for a repeated direction

Let $\Delta_j$ be the oblique round trip to shell $j$ less the radial
one at that same shell. On either proposed metric the excess factor
is $(1-u)^{-1/2}-1$, with $u$ given by the null-ray formula in the
[comparison](../row_26/alternative.md). Throughout the band, $F\le1$
and $a\ge1$, so $0<u\le .1$ for $0<\sin\psi\le.1$. The factor divided
by $u/2$ lies between one and
$b=2/(\sqrt{.9}(1+\sqrt{.9}))$ by rationalizing the difference.

Both flights share the path to the first mirror if the incident
direction is the same. In the ideal ratio, bound the excess beyond
the first mirror separately. For $R=I_3/I_2$ in the small-angle
limit this gives

$$
1+(R-1)/b\le\Delta_3/\Delta_2\le1+b(R-1).
$$

With a further 1% error on each **subtracted** timing excess, the
recorded ratio is **below 1.728** for the fixed contact ruler and
**above 1.740** for the alternative $a=x-.9\log x$. These are
prospective predictions. The common launch condition is essential.

On the [extended line](../row_26/ARRIVAL.md), D,B form contact 4
in reverse order. The oblique experiment would start at contact 1
(1600534729–1600534731). A shared opening does not transport an
angle or identify a propagation direction. Match the signs to the
same launched ray there, retain all misses, and identify the mirror
and first return on the sender's clock before applying the ratio.
The [two-branch test](bearing_candidates.md) checks both actual routes.
No clock gain, fitted mass or comparator from the two candidate
metrics entered the sign bound.

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_27
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$d/test_aim.py"
~~~
