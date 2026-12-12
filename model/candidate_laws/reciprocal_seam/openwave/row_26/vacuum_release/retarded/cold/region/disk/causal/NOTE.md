# Before the first signal reaches the survey

**A single bit read inside the smaller disk rules out one proposed balance.** Give neighbouring observers a freely travelling pulse of either sign and withhold its label. The interior readings carry information, and the larger group can always keep that information. Before the pulse reaches the rim, observers confined to the annulus receive the blank records. If those records determine its proper geometry, matching the enclosed volume can compensate the extra entropy on at most one of the two cuts.

The result uses no static lapse, pressure balance, geodesic assumption or fitted coupling. It distinguishes a new local launch against a blank from two ages of a pulse whose energy was already present. The latter comparison can be consistent with an unchanged exterior.

[Free disk and calibration](../NOTE.md) · [Executable](pulse.py) · [Readings](readings.json) · [Controls](test_causal_disk.py) · [Lean implications](Causal.lean) · [Held source survey](../held/survey/NOTE.md)

## One launch, then no bookings

The source uses the [charged loop](../held/loop/NOTE.md) at the origin once. Return the tag home, with its gradient common to all trials. The central station uses 38 exchanges for a positive, negative or retraced tour. With probabilities $p/2,p/2,1-p$ it adds one of the two signed electric circulations or zero. The stocks then stay parked and c2 advances freely. Keep the source label and preparation history away from the test receivers. Use fresh copies for each comparison. A label can be opened afterwards to calibrate the detection channel. In a second, supplied preparation use the smooth $s=5,m=4$ profile of the disk experiment.

Pair local comparison records by c3. Use the common survey at nominal cuts 8 and 16 on the periodic regular charts. The groups receive all internal electric differences and fluxes on their disks. An exterior observer receives only records local to the annulus up to the comparison under test. The pooled interior reports may be assembled later. Inferring a geometry at that later event from a larger causal history is a different experiment.

Write $C$ for oriented edge by face incidence and $H=C^TC$. In units of $\sqrt{18}$ let the displacements on the positive arm be $Cz$ and $P$. Each step gives
$$
 P'=P-Hz/3,\qquad z'=z+P'/3 .
$$
The raw one-face circulation has $z_0=\delta_0/\sqrt{18}$. Its local quadratic work is $1/18$. No current is booked after launch. Compact support grows by at most one face neighbourhood per step. The replay keeps a full extra pitch inside the inner cut through age 6 for the single tour and age 2 for the smooth profile. As a sensitivity check the first changed magnetic mean on face $(8,0)$ for the positive tour is $1/(3\cdot9^7)$ in raw units at age 8. Integer arithmetic and an independent propagation of all three edge orientations check this onset.

**Why the surrounding observers see the blank.** A trajectory of mean displacements is implemented by Weyl translations $D_n$. Free advance carries $D_n$ to $D_{n+1}$ up to phases. Each exterior operation supported away from the displacement commutes with it. For the magnetic displacement the sum of $P$ vanishes and its generator can use differences of $z$ internal to the support. Thus any sequence of those exterior instruments has identical branch probabilities, including adaptive choices made from the preceding observations. One can apply the [finite branch argument](../held/Capacity.lean) with age included in the record and $D_n$ in the intertwiner. This uses locality of the complete instrument, with no access to the controller or exchanges reaching the interior. Correlations with unrevealed interior readings do not distinguish the arms locally.

## A finite signal without an entropy fit

Let $e=\|Cz\|^2$, $b_0=\|P\|^2$, $q=z-P/6$ and $A=I-H/36$. The conserved work per occupied preparation is
$$
 6W=e+b_0-P^T H z/3=q^THq+P^T A P.
$$
Write $m=\max(e,b_0)$. Since $0\le H\le9I$, the magnitude of the cross term is at most $\sqrt{e b_0}\le m$, so $m\ge2W$. A receiver can select one bank before the trial by using the calibrated profile and age.

* For $e\ge b_0$ sum the measured electric differences weighted by the template $Cz$.
* Otherwise sum the magnetic readings weighted by $P$.

Subtract the blank means and retain just the sign of the result. This requires no simultaneous electric and magnetic measurement. The two occupied means are $\pm m$. At nonconstant eigenvalue $\lambda$ the c5 flux variance is $Y=\tfrac12\sqrt{\lambda/(1-\lambda/36)}$. The stream variance times $\lambda$ is the same $Y$ because $z=q+P/6$ with zero symmetrized blank covariance between $q$ and $P$. Hence the variance $v$ of either selected reading is at most $\sqrt3\,m$. The Gaussian signal has
$$
 m^2/v\ge 2W/\sqrt3 .
$$
Let $\Phi$ denote the standard normal cumulative distribution and $H_2$ binary entropy in nats. Given the blank the bit is fair. Given an occupied arm the chance of its sign is $\Phi(m/\sqrt v)$. With both occupied signs equally frequent the output is fair overall. The mutual information of this **one bit** with the three-way label is therefore exactly
$$
 p\,[\log 2-H_2(\Phi(m/\sqrt v))]\ \ge p\,[\log 2-H_2(\Phi(\sqrt{2W/\sqrt3}))] .
$$

The sign alone is fair after mixing, so its information is a correlation tested on the labelled calibration copies. **A receiver can also detect occupancy without any label.** On separate trials report whether the absolute value exceeds one blank standard deviation. With $d=m/\sqrt v$ the hit rate increases from $2\Phi(-1)$ on the blank to $\Phi(d-1)+\Phi(-d-1)$ on either occupied arm. This increases strictly for $d>0$ because the Gaussian density is larger at $d-1$ than at $d+1$. For the one-face tour at launch the probabilities are 0.31731 and 0.37028. With $p=1/2$ the pooled hit rate is 0.34379. For example, under independent trials with an exactly known blank rate, thresholding 50,000 pooled reports halfway between blank and mixture gives a one-sided Hoeffding error bound below $3\times10^{-8}$ under either hypothesis. This is a resolution forecast for the binary test only.

On either disk, each arm is an internal displacement of the blank with unchanged total disk flux and unchanged conditional entropy. Thus the increase in the entropy of the unlabelled ensemble equals its Holevo information about the arm. Restricting to the bit can only lower it. Restricting the larger algebra to the smaller one likewise cannot increase it. These arguments hold for every occupancy, even where finite differences do not approximate the entropy derivative. With the arm revealed, the conditional entropy change is zero. Comparing the two unlabelled groups must use the same hidden label and the same preparation.

**Sharper slope bound.** For the full canonical record algebra consider the single quadrature with weights $(Hq,AP)$ against the canonical readings. It is internal because of the spare pitch and $Hq$ has zero sum. This is a mathematical restriction of that algebra. The previous bit test needs only one raw bank. The quadrature has occupied mean $M=6W$ in magnitude. Multiplying the blank covariance in each mode by the work matrix $\mathrm{diag}(\lambda,1-\lambda/36)$ gives $\sqrt{\lambda(1-\lambda/36)}\,I/2$. Its variance is therefore at most $3\sqrt3 M/4$. The right derivative $\sigma_R$ of regional entropy at $p=0$ equals the average occupied-arm relative entropy against the blank by the [disk first law](../NOTE.md#a-local-calculation-without-an-exterior-reference). Restriction to this Gaussian observable gives
$$
 \sigma_R\ge M^2/(2\operatorname{Var})\ge 4W/\sqrt3 .
$$
These bounds apply to every nonzero compact displacement satisfying the support, zero-flux, c5 and measurement hypotheses, including after free advance. They concern local work. They do not identify a total gravitating mass or impose zero stress on the pulse.

## Why an unknown interior volume cannot rescue both cuts

Test a static **or evolving** reconstruction at a matched comparison. Grant a flat three-space blank and nested round cuts with radii $0<a<b$. Grant that the areas and intervening proper volume at fixed survey labels are fixed by the annular observers' unchanged records. This is a substantive locality assumption about the decoder. No hypothesis about the size or sign of the interior volume response is needed. Write $U$ for its change per unit occupancy. Both cuts enclose that same change. Moving a cut to restore the old enclosed volume changes its area by $-2U/R$, since $dA_0/dV_0=2/R$. Use the entropy excess above the blank at the same cut. Its blank derivative with the cut label vanishes. A finite cut transfer requires independent control of this interpolation.

With entropy density $\eta>0$ and residual $e_R$ in the [fixed-volume premise](../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
$$
 R(\sigma_R-e_R)=2\eta U .
$$
The two right sides coincide. Yet $\sigma_b\ge\sigma_a>0$. Consequently
$$
 \max(|e_a|,|e_b|)\ \ge\ \frac{b\sigma_b-a\sigma_a}{a+b}
 \ \ge\ \frac{b-a}{a+b}\frac{4W}{\sqrt3}.
$$
Subtract any allowed absolute error in the difference of the two right sides from the numerator before using the test. Even without the spherical price, if $\sigma_R=c_R U$ for some positive effective entropy change per volume, strict growth requires $c_b>c_a$. An ordinary decreasing area price cannot do this. [Lean](Causal.lean) verifies the finite scalar implications, with the locality, information and geometric hypotheses supplied separately.

## A second comparison with no new energy

At period 384 the 241 and 931 faces give area-equivalent blank radii 8.15077 and 16.02010. The [replay](readings.json) uses both periods and all eligible ages. It computes the regional slopes from the conditional Gaussian blocks with Arb at 140 decimal digits. The sign test uses the independent raw covariance. The table reports nats per unit occupancy, except the last column which is the signed change of the two-cut numerator divided by $a+b$ relative to age zero.

| Launch | Age | Bit information divided by $p$ | Inner slope | Outer slope | Minimum residual | Change with age |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One tour | 0 | 0.06874 | 3.97159 | 7.85192 | 3.86486 | 0 |
| One tour | 6 | 0.06346 | 3.89116 | 7.80950 | 3.86386 | −0.000998 |
| Smooth | 0 | 0.69148 | 58.41291 | 123.86398 | 62.39753 | 0 |
| Smooth | 2 | 0.67408 | 57.81905 | 123.55936 | 62.39589 | −0.001636 |

At $p=1/2$ the single tour at launch already gives at least 0.03437 nat of regional entropy gain from the bit. The receipt's `minimum_sign_at_half` gives the corresponding lower bound on the finite entropy combination before any geometric interpretation. The stationarity test itself uses derivatives.

The last column matters. For two ages of the **same existing energy**, the continuum relation $R\sigma_R(t)=R^2 E_* - I_*(t)$ with common normalization removes the energy term on subtraction. The change of moment $I_*$ can then be absorbed by a single interior volume change, with identical exterior records. The finite residuals above quantify the departure from that exact cancellation. This control is compatible with an already established common exterior in the continuum limit. It cannot set its absolute mass or establish the required interior volume change.

A comparison that includes the launch reservoir, replaces one stored energy by another, conditions on the source program, or reconstructs the survey using later records has different premises. A compact source newly launched against the blank is not evidence for the pre-existing exterior of a conserved gravitating mass. The result excludes the proposed simultaneous local reconstruction on the specified free pulse, without excluding gravity on another preparation.

From RER with the [disk dependencies](../NOTE.md#replay) run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal
d="${p//.//}"
python3 -B -W error -m "$p.pulse" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Causal.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
