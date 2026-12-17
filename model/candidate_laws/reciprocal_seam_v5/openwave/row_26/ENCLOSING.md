# Can observer records separate moving a source from adding to it?

**2a · Yes, on the calibrated three-answer receiver.** Moving a fixed
amount between two routes gives a total change consistent with zero.
Increasing both gives **1.00036** in units of the active interval
response. A direct count of odd answers gives **1.00017**. A second
receiver agrees on the transfer slopes, passes a third-aperture check and
still overstates the added amount by a quarter.

**2b · What remains for OW-26.** One particular difference of two
physical area responses would suffice to test the exterior total.
It does not require the source to consist of two shells. The entropy
records give a prediction for that comparison. We have no independent
measurement of those two area changes on these preparations.
The [released-probe and light predictions](../row_27/exterior_clocks.md)
also need a common geometry and a clock comparison.

[Plan](ENCLOSING_PLAN.md) · [Simulation](enclosing.py) ·
[Records](enclosing.json) · [Tests](test_enclosing.py) ·
[Lean identities](Enclosing.lean) · [Independent delivery control](ROUTE_PRICE.md) ·
[Why a single scale fails](area_reader.md)

## Same offers, two ways of counting

Use the [eight named World homes](../../research/holography/common/settled/scatter/README.md)
D B A C X Z U T on fork 204, v5 Level 202, job
`20261216-v5-r13952-02` shot zero. The manifest SHA-256 is
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive supplies their registration. The following trials are
simulated follow-ups in the [official reconstruction](../world/README.md).
All words, isolation, stock, preparations and readouts are supplied.

Use the neutral [centre and plus routes](../../research/holography/common/settled/scatter/RADII.md)
of 54 visits each. The two complementary exposures price an odd DB
or AC label at $2k$ and an even XZ blank at zero, $k=\pi/4$, after
removing the common phase. The two active labels occur equally.
Each route has half the offers. The two interventions use $t=\pm1/16$.

* **Transfer.** Increase the centre's active fraction to $1/2+t$ and
  decrease the other to $1/2-t$.
* **Load.** Increase both to $1/2+t$. The 54-visit transport cost
  also changes here. The [matched extensions](ROUTE_PRICE.md)
  isolate that contribution.

The [first experiment](../../research/holography/common/settled/scatter/REDISTRIBUTION.md)
sampled the transfer at $R=3/4$. Repeat at that aperture, $7/8$ and
$15/16$. $R$ is a prepared sign contrast. Follow the local tally
clocks on new copies at every aperture. Count a tick at the first
disagreement or return of two fair tallies, with a simultaneous
disagreement counted first. Keep duration, disagreement, tie and
miss counts. Separate X, Y and Z clocks give each route's combined
rate $\nu_i=\sqrt{\sum_j\nu_{ij}^2-1}$. A rim clock gives $\nu_R$.
Weight each route with $b_i=(1-\nu_R/\nu_i)/\widehat R$, using an
independent rim sign for $\widehat R$. Freeze both weights to
24 fractional bits. These rates use local pairs, without a common
elapsed time on the sphere.

The receiver keeps D, B or blank with probability $b_i$ and otherwise
takes a fresh reference answer with active probability one half.
Only the three-valued reply is public. The controller records every
replacement. On the **same offers** also run a control adding
$(1-N(R)/N(3/4))/(4R)$ to each retention probability, where
$N(R)=\sqrt{1-R^2}$. This remains a valid probability. Both
detectors give identical laws at the smallest aperture.

## A comparison that cancels the inner profile

For the aggregate active fraction $w$ the entropy in bits is
$H_2(w)+w$. The binary part cancels exactly between opposite
interventions. The entropy secant $C_R$ therefore equals the
active-fraction slope in law. Denote the weighted changes in active
probability by $p_i$. They are $(1/2,-1/2)$ or $(1/2,1/2)$.
The ideal calibration gives
$$
 F_R=R C_R=\sum_i (1-N(R)h_i)p_i=P-N(R)Q,
 \quad h_i=1/N(r_i),\quad P=\sum_i p_i,\quad Q=\sum_i h_i p_i .
$$
Here $r_i$ is the norm of the three sign means. Any fixed unknown
$h_i$ cancels from the intercept. This is also true for an integrable
interior distribution. At $A=3/4$, $B=7/8$, $C=15/16$, set
$x=N(A),y=N(B),z=N(C)$. Use only the extremes to predict
$$
 P=\frac{xF_C-zF_A}{x-z},\qquad
 F_B=\frac{(y-z)F_A+(x-y)F_C}{x-z}.
$$
The control adds $P(1-N(R)/x)/4$ to $F_R$. It preserves the line,
the transfer slope and the first aperture. Its loading intercept
is $5/4$. Testing the line alone cannot select a source strength.
The pooled one-report probabilities agree on transfers. Fixed counts
per route make the batch variance sensitive to the changed weights.

## Receipts and uncertainties

Each entry under an aperture is the entropy change **in bits per unit
$t$**. The held residual is measured minus predicted $F_B$. The odd
estimate is four times the slope of the average odd frequency on one
uniformly selected pair, counting failed selections as zero.

| Change | Reader | 3/4 | 7/8 | 15/16 | Intercept | Held residual | Odd estimate |
|---|---|---:|---:|---:|---:|---:|---:|
| Transfer | Clock | .18228 | .11411 | .07678 | .00013 | −.00025 | .00018 |
| Transfer | Control | .18255 | .11454 | .07696 | .00024 | −.00006 | .00018 |
| Loading | Clock | .26882 | .47557 | .61881 | 1.00036 | .00039 | 1.00017 |
| Loading | Control | .26887 | .55135 | .74522 | 1.25039 | −.00036 | 1.00017 |

Use $n=2^{27}$ per route and arm. For the 32 calibration and odd
proportions use error .00029. Each sign mean has twice that error.
For the 96 public proportions including active totals use .00021 on
$2n$ answers. Hoeffding and a union bound give joint sampling failure
below $2.1\times10^{-8}$. Shared offers do not require independence
between readers. The original transfer check used .54 as an upper
probability check. Loading can raise the blank above .54. We used
[.20,.58] throughout after that check failed, retaining the same
.67 bound on the absolute derivative of $-p\ln p$. The seed and
interventions stayed fixed.

Propagating endpoint errors through the linear formulas gives
intercept errors below .02739 for public entropy, .00945 using the
equivalent active slope and .00577 for clock calibration including
rounding. The odd estimate has error .01856. The held residual has
error below .02054 from entropy and calibration together. These are
sampling errors on the specified preparations. Independently, the
[background test](background.md) allows a uniform density change
beside the compact one. The offset reader still fails on loading.

## Independent spatial follow-up

The [station comparison](STATION_RATIO.md) is now available on
separate continuation trials with the same source settings. It
rejects the offset receiver even with a common unknown gain on the
assumed supports. [Three settings](station_bound.md) also reject
that receiver without specifying the centre under a calibrated
monotonicity assumption. Both use a selected relay and ruler.
The physical area comparison remains open.

## The minimal geometric comparison

Under the [spherical first variation](../../research/holography/common/settled/scatter/CUTS.md),
suppose the measured changes have common compact support inside A,
the reference curvature radius is $a$ and the areal stations are
$aR$. Let $D_R=-R\,\delta A_R|_V/(8\pi a^2)$ on the **same** sources.
Then $D_R=M-N(R)J$ for the total geometric mass increment $M$ and
another interior moment $J$. The following one scalar check is
necessary and sufficient for the exterior normalization $M=P$,
$$
 x(D_C-F_C)=z(D_A-F_A).
$$
It is weaker than stationarity at each cut. The [Lean proof](Enclosing.lean)
checks this equivalence and the nuisance cancellation for arbitrary
finite profiles. The geometry and energy premises are explicit.
With independently measured energy slope $E$ and interval $\Delta$,
$E\Delta=2kP$ and $a\Delta=2kG$ would give $aM=GE$. Neither physical
conversion is established by choosing a clock unit.

A single homogeneous area response [fails](area_reader.md) the joint
transfer and loading slopes. An area computed from the same retention
formula would simply repeat the forecast. The outstanding comparison
is an independent fixed-volume area contrast or a radial station
measurement on the matched preparations. A common physical lapse,
null rays and calibrated energy are further requirements for the
[exterior force and bending](../row_27/exterior_clocks.md).
An observer reading the [charged returns](clock_aperture.md) through
one fixed shutter cannot provide that geometry either.

## A shorter alternative if the support is known

Suppose the response to each unit loading is nonnegative and supported
in $0\le r\le1/\sqrt{2}$. At the first aperture the weight $1-x/N(r)$
then lies between $l=1-\sqrt2 x>0$ and $h=1-x$. Let $u,v$ be
the two geometric totals for one unit on the centre and outer route,
with first-cut responses $c,d$. Matching the physical loading and
transfer gives $c+d=h+l$ and $c-d=h-l$, after doubling the half-weight
measurements. Thus $h=c\le hu$ and $lv\le d=l$. An independent
exterior transfer null gives $u=v$, forcing **both to equal one**.
This is [endpoint_support](Enclosing.lean). With absolute errors
$e$ on $c,d$ and $b$ on $u-v$, both totals lie in
$[1-e/h-b,1+e/l+b]$. Small $l$ amplifies the upper error.

Support is essential. Give each route positive mass $5/4$ and inverse
local lapse $(h_i+1/(4x))/(5/4)$. The resulting shell radii are
.42083944 and .71660878, inside the first cut. They reproduce the
offset receiver's line exactly. The second radius exceeds the required
support limit by only .00951. Neither that support restriction nor
the geometric measurements follow from the register.

## Repeat from RER

```sh
m=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_26
.venv/bin/python -B -W error -m "$m.enclosing"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Enclosing.lean")
```
