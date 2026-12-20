# Can the survey and the entropy reader use separate detector noise?

**Yes, on the same admitted reports.** From two components of a
loop reading, homes 0 and 319 can extract an estimate of a
statistical radius and a separate input to an entropy reader.
The errors are independent given settings and admission. Across
406,352 admissions the two estimates resolve decreases in angular
area and outside capacity along the proposed change. The difference
after conversion is compatible with zero. Three gain checks miss
their individual limits.

**Which volume is held fixed?** The construction varies the
probability of an active question and its angle on a family of
statistical balls. This is different from redistributing the
opening loads at fixed total in the [finite screen example](../../../../code/finite_screen_audit/README.md).
Neither calculation identifies equal proper volumes. The
[physical test](../../unison_loom/GRAVITY_ENTROPY.md) still needs
an independent survey of the same regions and a calibrated
source on the same clock.

[Design](PLAN.md) · [Measurements](study.json) · [Audit design](AUDIT_PLAN.md)
· [Opening check](opening.json) · [Gain checks](audit.json) · [Tests](test_rim.py)

## 1 · What is shared?

Use the two [contact panels](../surface_recovery/README.md#replay)
of 768 paired Level 2 settlements each. Check the separate 48
and [96 further starts](../contact_phase/README.md#replay) as
controls. Each delivered Spindle field comparison agrees with its
Loom counterpart. Count that record once. The laws differ in the
hand turn, which this test leaves out. The final law remains open.

Use the [existing matching](../../unison_loom/aperture.py) of each
six-edge ring with a comparison just outside it and two auxiliary
comparisons. Take the first 24 reports or stop at settlement.
A home offers a question when the total at its outside comparison
is odd. It admits the loop reading when the outgoing load of the
home on the ring differs from one. Let $F$ record admission. Keep
the original one-sided gate calibration $q$ and the auxiliary
uniform and bits of the [rim reader](../../unison_loom/RIM.md).
The [reconstruction](reports.py) uses earlier measured transfers
and contrasts. Neither the signs of the hand nor any loop answer
set its phase.

## 2a · Two readings of one admitted report

The doublet trace of a unitary two by two matrix is real after
removing half its determinant phase. The opening pulse of angle
$z$ contributes $-z$ to that phase. The later drift contributes
minus one third of the central electric reading computed by
the response rule. Sum those phases around the oriented ring.
The ambiguity of a whole turn changes both corrected components
by a common sign. Both readers square their inputs.

Write the corrected real and imaginary reports as $X,Y$ with
means $a,0$ and independent Gaussian errors of variance three.
The predicted magnitude gives the question coordinate
$v=1-a^2/4$. On the first report it also follows from the
[quaternion half paths](../../unison_loom/RULER.md).
Throughout the later reports use the actual coupled settings.
The [two new readers](estimate.py) use

$$
 P=X+Y/\sqrt2,\quad Q=X-\sqrt2 Y,\qquad
 H=\exp(-P^2/3),\quad Z=1-(Q^2-9)/4.
$$

The covariance of $P,Q$ is $3-3=0$. Joint normality gives
independence with variances $9/2,9$. The expectation of $Z$ is
$v$. Individual answers can lie outside the unit interval.
For a normal variable of mean $a$ and variance $d$, the
exponential moment at order $j$ is
$\sqrt{3/(3+2jd)}\exp[-ja^2/(3+2jd)]$ by completing the square.
Thus $E H=h(v)=\exp[-(1-v)/3]/2$, exactly the mean of the earlier
blank ingredient. The new second moment differs. The blank uses
the old threshold with this H. For fixed settings, replace $F H$
by $q h(v)$ in its expectation. The same binary outcome law
and outside multiplicities follow under the original conditioning.
A new Fisher metric for the pair of readings does not follow
from equality of this mean.

Conditional on settings and admission, the mean product of the
two centred errors is 0.00067 with a 95% allowance of 0.00593.
If both use P and correct for its variance, it is 0.54535
against 0.54414 predicted. This control deliberately reuses
the noise. Rotating the axes a quarter turn changes mean Z
from 0.50737 to 0.00766. The [opening audit](opening.py)
checks all 92,232 offers across the four panels by direct
block multiplication, a second quaternion calculation and
the reciprocal gate decision. The largest numerical difference
in the checked predictions and components is below $2\times10^{-15}$.

### Can a different split reduce the survey noise?

**Nine is the smallest possible variance for the second
Gaussian input in this class.** Require two independent scalar
linear readings with the same unknown mean a, each from
the same corrected pair. Require a fixed function of the
first input in $[0,1]$ with exactly the original expectation
$h=\exp(-a^2/12)/2$ on an interval of a. A randomized
function can be replaced by its mean given the input.
This keeps the earlier bounded ingredient. A requirement
on the final blank probability alone would be weaker.

Write the readings as $X+cY$ and $X+bY$. Independence forces
$bc=-1$, so their variances $d,D_2$ satisfy
$(d-3)(D_2-3)=9$. Let $g$ be the first reader and $\phi_d$
the centred Gaussian density of variance d. Shifting that
density gives

$$
\int e^{at/d}g(t)\phi_d(t)\,dt
 =\tfrac12\exp\big[a^2(1/(2d)-1/12)\big].
$$

Both sides are entire in a by Gaussian domination on compact
sets, so equality on the interval extends to zero and the
imaginary axis. At zero the measure on the left has mass
one half and a strictly positive second moment. Differentiating
twice therefore gives $d<6$. The right side is the transform
of half a centred Gaussian of variance $d(6-d)/6$. Equality
on the imaginary axis fixes the measure by Fourier uniqueness.
Dividing the two densities determines the reader almost everywhere,

$$
g(t)=\tfrac12\sqrt{6/(6-d)}\exp[-t^2/(2(6-d))].
$$

If the peak exceeded one it would exceed one on an interval.
Thus $d\le9/2$ and $D_2\ge9$. Our split attains both bounds.
The [Lean algebra](RimNoise.lean) checks the variance trade and
the last implication. The transform argument uses a continuum
of specified settings. A finite list of settings alone need
not identify this reader.

## 2b · Testing a change of statistical volume

At $q_0=1/2$, $w=9/16$ write $B(v)=\arcsin\sqrt v-\sqrt{v(1-v)}$.
In the original ruler units use $A=qv$ and $V=2\pi q^{3/2} B(v)$.
Differentiate in $u=1-q$. The proposed change holds this V fixed,
with $q_0 v'=D=3 B(w)/(2 B'(w))$. The predicted loss of area is
$\Phi=w-D=0.0968693$. Keeping the angle fixed gives 0.5625.

Fit $E H=A_h+B_h(h(v)-h(w))$ and $E Z=A_z+B_z(v-w)$ by
inverse conditional variance. With the original offset $c$,
gain $\lambda$ and $s=1/3$, the inferred losses of angular area
and mean log outside multiplicity K are

$$
 -A'=A_z-D B_z,\qquad
 -K'=\lambda\ln 4\,[A_h-c-B_h s h(w)D].
$$

The reference conversion from angular area to nats is
$\lambda s h(w)\ln 4$. At the nominal reference the blank
probability is one half. Only with that saturation does the
entropy derivative equal $-K'$. Keep the measured intercept
free in the calculation. The response shapes are assumptions
in the derivative interpretation. Without them the fits estimate
weighted projections on the observed settings.

| Reports | Admitted | Angular area loss | Outside loss in nats |
|---|---:|---:|---:|
| First panel through 24 | 202,635 | 0.07843 ± 0.04160 | 0.00788 ± 0.00264 |
| Second panel through 24 | 203,717 | 0.06671 ± 0.04149 | 0.00910 ± 0.00263 |
| Both through 24 | 406,352 | 0.07256 ± 0.02933 | 0.00849 ± 0.00186 |
| Both at opening | 42,346 | 0.01573 ± 0.11238 | 0.00339 ± 0.00715 |
| 48 other starts through 24 | 12,257 | 0.18786 ± 0.17107 | 0.01292 ± 0.01082 |
| 96 other starts through 24 | 25,291 | 0.11058 ± 0.11907 | 0.01168 ± 0.00754 |

The allowances are nominal 95% bounds per contrast. On the two
large panels the difference between the inferred losses after
conversion is 0.00125 ± 0.00347 nats. Holding the angle instead
gives outside loss 0.05609 ± 0.00109. Replacing v with the survey
calibration in the volume gives slope
$D B_z B'(A_z)-3B(A_z)/2$ in units of $2\pi\sqrt{q_0}$.
Its interval is −0.01233 to 0.06782. Zero remains possible.
At opening alone the data leave even the signs of the losses
unresolved. Of the pooled admissions only 449 have $v\le1/256$.
No small-radius limit is inferred.

### Where the tests disagree

The H gain misses one at opening on the first panel and on
the overlapping pool. The Z gain on both panels through 24
is 1.05726 ± 0.05211. These are three individual misses out
of twelve gain tests. Each estimate is within the simultaneous
bounds on the twelve. The [audit](audit.py) recomputes the
weights from centred sums. It retains all three misses.
Reflecting Y gives a pooled H gain of 1.04606, 3.56 standard
errors above one. The reflected Z gain is 1.00621.
The controls reuse data. The discrepancy has no established
cause. In the family of the original twelve gains and twelve
losses, both losses still clear zero through 24 in both large
panels separately. This establishes sensitivity on this
calibration while leaving exact normalization open.

### Uncertainty calculation

For independent weighted errors with variance sum T and scale
b, use $\sqrt{2T\log(2/r)}+b\log(2/r)$ at risk r. For H use
Bernstein with scale one third of the largest absolute weight.
For Z the variance per reading is $(162+36a^2)/16$ and the
scale is 4.5 times the largest absolute weight. Indeed the
centred normal square with Gaussian variance d has log moment
generating function bounded by its variance times
$t^2/(2(1-2d|t|))$ for $2d|t|<1$, by expanding the Gaussian
integral. Divide by four for the Z error. Independent sums add
the variances and take the larger scale. For the error product
condition on all H readings and use them as weights. In the
deliberate reuse control, bound the second moment by the variance
of the squared-input reader since the H residual is bounded by
one, then apply Chebyshev. For the volume, take a joint rectangle
using risk 0.025 on each coefficient and check both endpoints
and every stationary point. The simultaneous checks divide risk
0.05 by the stated family size. All these are checks under the
specified conditional detector laws. Settings are shared and
the panels have served earlier analyses.

## Replay

Use the [four paired archives](../contact_phase/README.md#replay).
The first command verifies the manifests and deliveries and writes
the intermediate readings outside the repository's tracked files.
The results bind each manifest digest and the standalone kernel.

~~~sh
p=model.candidate_laws.unison_spindle.independent_rim
python -B -m "$p.reports" temp/contacts temp/relays temp/shared temp/meetings temp/rims --workers 4
python -B -m "$p.study" temp/rims --out temp/measurements.json
python -B -m "$p.opening" temp/contacts temp/relays temp/shared temp/meetings temp/rims --workers 4 --out temp/opening.json
python -B -m "$p.audit" temp/rims --out temp/controls.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/independent_rim
lean model/candidate_laws/unison_spindle/independent_rim/RimNoise.lean
~~~
