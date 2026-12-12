# One extra setting holds the resolution volume fixed

**The six neighbours can hold the volume of their voltage fluctuations fixed and measure a shrinking transverse ellipse.** Its area ratio recovers the work change **25/1224** exactly on paired preparations. A second reader gets the same total voltage and cannot make this adjustment. Repeating the fractional shrinkage on three concentric spheres would violate a necessary geometric test.

[Replay](read.py) · [Bounds](readings.json) · [Independent comparisons](test_volume.py) · [Finite identities](Volume.lean) · [Two contact measurements](../resolution/NOTE.md)

[Three calibrated inputs and the fourth charge test](../../../../../../row_27/catalogue_link/geometry/survey/inputs/NOTE.md) · [Six releases after the volume adjustment](../exterior/NOTE.md)

## Two controls on the same six readings

Use the [retained comparison](../NOTE.md) at faces 77348 and 77458 and the six signed [outside contacts](../../../joint/NOTE.md) in their published order. These are calculated preparations on **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Keep every service and reference exit. Use a fresh copy for each wait, with one c3 advance per continuing record as before. At any one wait retain

$$
 X=(E_4,(E_7+E_{10}+E_{11})/3,(E_{22}+E_{23})/2),\quad
 Z=X_1+3X_2+2X_3.
$$

The measurements here are unrounded. On the active fraction $\epsilon=1/1024$, change the three service probabilities from $1/6$ by $t p + z q$ and the three reference probabilities by the opposite amounts. Write $p=(-1,0,1)$ and $q=(1,-2,1)$. The measured field work slopes per active fraction are $W=25/1224$ and zero. The charge gradients of the control redistribute the sixteen contact contributions. Their combined field work stays fixed. For the adjustment below the sum of absolute contributions is at most $(4299/1870)W$ by convexity between the two endpoint adjustments. The support remains inside the [same enclosure](../ledger/NOTE.md).

The three initial means multiplied by 204 are $(43,107,174),(-102,102,204),(-43,97,132)$. Let $g,h$ be their contrasts with weights $p,q$ in voltage units. The retained service minus reference mean displacement is $u=(-25,-29,-30)/136$ at every wait. The mixture mean stays fixed and the operation's own second moments cancel between placements. With $M(v)=vu^\top+uv^\top$ the measured covariance therefore satisfies
$$
 \Sigma(t,z)=\Sigma_0+\epsilon M(tg+zh),\qquad
 \operatorname{Var}Z=s+2\epsilon t K,\quad K=(1032/17) W=1075/867.
$$
Here $s$ is the reference variance at the chosen wait. A common clock calibration pairs the records. The reference covariance can vary with the wait.

## Match volumes before looking at the area

Use $D=\det\Sigma$ and $V=\sqrt D$, omitting a constant ellipsoid factor. The slope of $\log V$ per active fraction is $J(v)=v^\top\Sigma_0^{-1}u$. The [Lean expansion](Volume.lean) removes the cubic term since $M(v)$ has rank at most two. Opposite settings cancel the quadratic. Thus for $a=1/20$ the observers can set
$$
 r=\frac{D(a,0)-D(-a,0)}{D(0,a)-D(0,-a)}=\frac{J(g)}{J(h)}.
$$
This calibration uses only four determinant readings. For any $0<t<1/9$, the settings $(t,-rt)$ and $(-t,rt)$ have exactly equal $V$. Their common volume can differ from the centre by order $t^2$. Since $J(h)>0$, the implicit function theorem also gives a local path with $D=D(0,0)$ and $z'(0)=-r$.

On separate copies subtract the best linear prediction from $Z$ of each of $X_1,X_2$, with intercepts. Call $A$ the square root of the determinant of the two residuals' covariance. This is the ellipse area divided by $\pi$. The Schur complement gives $s(t)A^2=4D$ with $s(t)=s+2\epsilon t K$. The same ratio holds with any fixed complementary pair of linear combinations since only the factor 4 changes. Hence
$$
 \frac{A_-^2-A_+^2}{A_-^2+A_+^2}=\frac{2\epsilon t K}{s},\qquad
 \frac{1}{\epsilon}\frac{d\log A}{dt}\bigg|_0=-\frac{K}{s}.
$$
These are second-moment identities without a Gaussian assumption on the mixture. At $t=1/20$ the ratio exceeds $1.65\,10^{-6}$. These are expectations. No trial bank with that precision was acquired.

## A second volume on exactly the same copies

Instead read $(Z-3E_{10}-2E_{23},E_{10},E_{23})$. Both readers agree on every transverse field and on the displacement $u$. Only the last idle mean changes, by $(-1,0,1/2)$. This removes the entire response to $q$. The zero-work adjustment leaves this reader's volume unchanged while the work direction reduces it. The two instruments retain different information about a static offset. A fixed invertible change of units could never reverse a log-determinant slope.

| Log-volume slope divided by active fraction | Work direction | Zero-work control |
|---|---:|---:|
| Three averages | 0.011 to 0.016 | 0.033 to 0.042 |
| Second reader | −0.031 to −0.018 | 0 |

The [spectral intervals](../../../joint/NOTE.md) give the blank $G$ for both readers and $\det G>68$. The replay bounds $v^\top G^{-1}u$ by enclosing each numerator and denominator separately in the blocked coordinates. The first moment gives $G>1.4I$. Each reader contracts the moving fields, since these have identical readings within each group. Initial means have norm below 1.75. Adding the stationary transfer $2u$ and the free multiplier bound $2/\sqrt3$ on the moving launch gives norm below 4.4 on transfer and 10.25 on a reference tour. Weighting their squares by $(548,204,64)/816$ and diluting bounds $\|\Sigma_0-G\|<0.015$. This adds at most $0.015\|v\|\|u\|/1.4^2$ to the blank slope error and gives $71<s<73$. These estimates apply to every allowed wait and exterior completion. In particular $0<r<16/33$. The control determinant difference exceeds 0.0004. Errors below $10^{-7}$ on each calibration determinant suffice for an absolute error below 0.001 on $r$.

## An independent communication comparison

For positive waits the [writer and finite sum code](../../../joint/NOTE.md) still measure a capacity slope within **5%** of the log-area slope on the adjusted path. The three initial $Z$ means are equally spaced. In the derivative estimate replace H minus L by $(1+r)(\mathrm M-\mathrm L)+(1-r)(\mathrm H-\mathrm M)$. Both weights are positive and the weighted lengths still total $50/51$. The absolute derivative weights sum to $2(1+r)<4$ after collecting idle outcomes. The coupled rounding estimate still applies since $6(1+r)/\epsilon<12288$. The capacity slope thus differs from $-K/s_{\rm blank}$ by less than $1/1250$. Replacing the blank variance by the mixture variance costs at most $0.21K/s_{\rm blank}^2$. The replay checks the combined relative error with the tighter spectral endpoints.

This realizes the [volume adjustment](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) on the span of these two changes of preparation. The independent replay uses seven waits through count 211 on a finite exterior, two complementary pairs, and direct integration of the 43,776 sum bins at counts 1 and 63. The communication comparison concerns a fractional area slope. A common entropy per unit proper area still needs independent calibration.

## What an enclosing survey would have to do

A three-dimensional covariance measures uncertainty in three voltage combinations. Two independent geometric comparisons are still missing. The readers need evidence that their coordinates measure three proper separations and that their boundary areas belong to nested regions around the same source.

There is a sharp check before assigning any pressure. In the [weak-field two-survey relation](../../../../../../experiments/modular_monopole/README.md#from-an-area-survey-to-attraction), suppose the change of rest curvature is confined inside the smallest sphere. Then $F_R=2\delta V_R-R\delta A_R$ must be affine in $R^2$. Try taking any three waits as cuts at $a,2a,4a$ with a common calibrated fractional area response. If the fractional deficits per active fraction were the three measured $x,y,z\in(K/73,K/71)$ at fixed volume, then
$$
 \frac{4F_a-5F_{2a}+F_{4a}}{4\pi a^3}=4x-40y+64z>108K/300.
$$
The required value is zero. At least one fractional slope needs a correction larger than $K/300$. This excludes copying the same resolution response to those three proper cuts at unit fractional gain. A common nonzero gain scales the discrepancy. It leaves independent spatial surveys open. A different observer wait does not itself define another radius. Even an accepted spatial survey would still require the [total source and boundary stress](../ledger/NOTE.md) for a release prediction.

Run from RER with the mounted archive for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.volume
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Volume.lean")
~~~
