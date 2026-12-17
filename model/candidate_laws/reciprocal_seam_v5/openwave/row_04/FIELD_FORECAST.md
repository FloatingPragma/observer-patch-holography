# Two homes predict a third home's charge record

**2a · OW-04.** In each of [twelve resolved paths](FIELD_SITES.md) the
home with a distinct charge and one neighbour compare four early rates
apiece. Without a launch phase or an answer from a third home they
predict its next eight rates. Across all 17 choices of neighbour, the
largest absolute difference from an independent simulated bank is
**below .00417**. At phase zero, copying location after every active layer
changes the comparison. The same forecast misses by **more than
.18** at some stop on each branch.

[Forecast](field_forecast.py) · [Banks and predictions](field_forecast.json) ·
[Checks](test_field_forecast.py) · [Release replay](field_release.py)

## A named comparison

**2b · Registration.** Level 202 v5 job 20261216-v5-r13952-02, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [shared records](field_sites.json) locate each station in all four
[World charts](../world/README.md) at the seven receivers. Changing
receiver translates the positions. Changing chart preserves the names
and contact order. The active displacements span at most two directions.

In case 0 observer 0 receives origins 1512738930, 1512738942 and
1512738943 at opening counts 8008, 8007 and 8006. For a new release
use **8930** and **8942** as the two reporting homes. Ask at active
visits 1–4 of 8930 and 2,4,6,8 of 8942. Predict the readings at visits
5–12 of **8943**. At relative phase $+\pi/2$ the first prediction is
.508778. The independent bank gives .508289 and the ideal rate is
.507682.

For every case use every adjacent neighbour of the original tag.
Among unprepared homes choose the largest number of contacts from the
tag along the path, breaking ties by lowest key. Every observer counts
its own incident contacts after release. List $n$ ends locally at
active visit $n$ times that observer's degree. Including waits, the
list ends at continuing record $n$ times the number of layers. For
8943, visit five occurs at record nine, followed by a wait at ten.
Remaining disjoint turns and diagonal prices leave this charge marginal
unchanged. A wait accrues electric phase. No conversion from an opening count, physical
distance or synchronized time is needed.

## What goes into the prediction?

Each bank asks once per copy whether the distinct **charge** is here.
No colour reading is used. Keep the entire eligible path, fixed exterior,
local priority order and [registered action](../../SPEC.md#release-and-detection).
On the sharp launch the distinct charge starts at the recorded home.
On fresh phase launches superpose this alternative with the whole
exchange to the chosen neighbour, including its changed link, with
amplitudes $(2,e^{i\theta})/\sqrt5$ for $\theta=0,\pm\pi/2,\pi$.
The repeatable preparations, coherent phase setting, activation, power
and terminal detectors are supplied. No steering occurs during motion.

For a contrast $j$ in thirds, only the path to its new position has
changed fields. At position $i$ the diagonal price is $D_i=j^2d_i/108$
where $d_i$ counts path links. The forecast uses analytic two-site
turns. On an active edge $i,k$ set $g=\pi/4$, $d=(D_i-D_k)/2$ and
$w^2=g^2+d^2$. Multiply
$\cos w\,I-i\operatorname{sinc}w(dZ-gX)$ by
$\exp[-i(g+(D_i+D_k)/2)]$. Other positions take their own diagonal
phase. Compose these layers to obtain the one-list transfer $U$.
The simulated detector banks instead exponentiate the layer matrices.

Let $a,b$ be the entries of row $i$ of $U^n$ at the two launch homes.
The predicted rate for an unknown normalized preparation there is

$$
\frac{|a|^2+|b|^2}{2}+
\frac{|a|^2-|b|^2}{2}z+
\Re(\bar a b)x-\Im(\bar a b)y .
$$

For amplitudes $u,v$, $z=|u|^2-|v|^2$ and $x+iy=2\bar u v$. Average
these quantities for mixtures. Fit all three by linear least squares on
the eight early rates alone. Each design has rank three. Reversing
both transfer and preparation by complex conjugation flips $y$ without
changing any rate. Its reported sign uses the registered phase convention.

The last two terms give the signed excess above the same populations
without coherence. Check that excess by half the difference of two
opposite phase banks. Each quadrature reaches magnitude above .105 at
a held stop on every branch. The largest sampled discrepancy is below
.004. A location copy at launch alone gives the same law as a random
mixture of opposite phases. This control passes with zero ideal excess.
The failing control uses phase zero and copies after **each** layer,
starting after the first turn. It changes the subsequent process.

## Can each home reconstruct the field separately?

**Yes, within the same two-position launch model.** The
[separate fits](test_field_forecast.py) use just one home's four
frequencies at a time. All 34 resulting four-by-three matrices have
smallest singular value above .00436. Each observer independently
recovers all three launch coordinates in the exact model, then the
charge distribution over the **whole path** at any later stop. They
share the preparation support, action, schedule and phase convention.
Only their sampled inputs are independent.

For these separate fits project the fitted vector onto the unit ball
if necessary, to give normalized nonnegative probabilities. For every
free or launch-mixed bank the held discrepancy is below .0404 and
the largest total variation distance from the ideal distribution over
lists 0–12 is below .06. Only the designated third site's held rates
are sampled at lists 5–12. The two independent fitted vectors differ
in Euclidean norm by less than twice .0692. Thus the forecasts agree
within **.0692 in total variation at every age**. Indeed, for any
subset of positions its probability difference is bounded by half
the launch-vector distance, the positive eigenvalue of the two-by-two
difference of launch densities. A common unitary preserves this bound.
Agreement alone gives no accuracy guarantee against a shared model error.

For inverse $B$ define $K=\max_{v\in\{-1,1\}^4}\|Bv\|_2/2$.
Convexity and nonexpansion of projection bound the total variation
error by $K$ times the maximum rate error. Of 34 fits, 33 have
$K<31.5$. For **1511357851** in case 2 it reaches 177.49, so the error
bound at .005 input uncertainty is nearly .89. The pooled fit is much
better conditioned. On the repeatedly copied banks, the 33 held
discrepancies each exceed $(1+K)\cdot .005$ at some stop. The remaining
home already rejects free evolution from its four rates. Its raw
vector has norm above 30, exceeding the allowed $1+2K\cdot .005$.

## Precision and replay

The receipt records separate binomial banks of 262,144 trials per
frequency, with different random streams for early and held answers.
Across $17\cdot7\cdot16=1904$ frequencies the union bound
$3808\exp[-2(262144)(.005)^2]<.008$ bounds the chance that any misses
its ideal rate by more than .005 under independent trials. Maximum
absolute row sums of the inverse and its propagation to the third
home are below 13.2 and 5.58. The signed map is below 5.59. Thus
simultaneous errors at that resolution cost at most .066 per launch
coordinate and less than .033 including the held comparison. This
assumes exact gates, matched copies and unbiased detectors.

In the [JSON](field_forecast.json) each branch gives local visit counts.
Within each row, `early` and `held` give sampled frequencies, `ideal`
the calculated held rates, `launch` the fitted $(z,x,y)$ and
`prediction` and `signed` the linear forecasts without clipping.
These are conditional predictions on the identified paths. They do
not establish automatic release, a proper-time unit or spatial binding.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_forecast"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_forecast"
~~~
