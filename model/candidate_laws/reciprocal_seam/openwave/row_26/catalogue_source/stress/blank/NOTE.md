# Six outside contacts recover the change in field work

**A pulse alone leaves the work undecided. The same pulse against the actual local voltages fixes a signed variation.** At one matched record after the opening, six contacts outside the serviced pair can recover the source slope $35/816$ by comparing their own squared readings. The entropy slopes of those noisy readings give it to within $0.000176$ work units per active fraction. No signal label or voltage tag enters their decoder.

[Source calculation](response.py) · [Source bounds](readings.json) · [Outside comparison](outside.py) · [Contacts and bounds](disjoint.json) · [Lean identities](Blank.lean) · [Tests](test_response.py) · [Conditional entropy](../budget/NOTE.md)

## The two comparisons

Use the [three voltage preparations](../../opening/NOTE.md) on 1360241572 toward 1360241575. The contacts come from release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups on the supplied stationary gradients, c5 ground and [c3 record pairing](../../../../../SPEC.md#declared-construction). The source phases were already known.

With probability $1-\epsilon$ start from neutral singles and zero mean field, with $\epsilon=1/1024$. Within the active fraction, take the three voltages $v_i=(-341,-306,-236)/204$. For each put probability $1/6+t x_i$ on service and $1/6-t x_i$ on parking. Use $\sum x_i=0$ and $|t|<1/18$ for the directions below. On service the repair shifts the contact by three with probability one half. Keep all outcomes. At $t=0$ the active weights of idle and shifted outcomes are $p=(1/4,1/12)$ per voltage with derivatives $u_i=(-x_i/2,x_i/2)$. Write a prime for the derivative at zero **divided by the active fraction** on the full mixture.

The [first inverse phases](../../opening/PHASE.md) on separate source copies predict

$$
 W'=35(-x_L+2x_H)/2448.
$$

This holds also for [the additive mode clock](../NOTE.md) since its extra price is common and $\sum x_i=0$. In direction $(-1,0,1)$ the slope is $35/816$. Reversing it gives the opposite. Direction $(2,-3,1)$ gives exactly zero even though the third moment of the serviced contact changes by $3675/4624$.

## Reading an entropy slope

At a contact take one signed electric quadrature $Y$ on each fresh copy. Its partner uses the opposite sign. Use the same absolute calibration in every trial. The local neutral blank gives $g=N(0,s)$ with variance $s$. By [the c5 covariance](../../../../row_02/dressed_charge/PATH_CLOCK.md#full-field-calculation) and free transport each displaced outcome gives $g_a=N(\mu_a,s)$ in that same instrument. These are full distributions. The opening values before the free step are $\mu=(v_i,v_i+3)$ per voltage. At each receiver one field step later they are the local static values and those values minus $1/3$.

The neutral blank's surprisal is $-\log g(Y)=\mathrm{const}+Y^2/(2s)$. Its mean slope $K'$ gives $sK'/18=\sum_a u_a\mu_a^2/36$. At the opening this equals $W'$ exactly. Independently, if $w_j$ is the squared projection of the contact onto mode $j$, $s=9\sum_j w_j\lambda_j/\Omega_j$. The one-wait visibility at the opening therefore gives $-\log|C_1|=\sum_j(w_j/4)(1-\cos\theta_j)/\Omega_j=s/648$. This uses the coherent inverse calibration, while a blank variance can be taken directly.

The step bound $\lambda\le9$ gives $\Omega\le3\sqrt3/2$ and $\lambda/\Omega\le2\sqrt3$. At the source $\sum w_j\lambda_j=2$ and $\sum w_j=59/204$, so $6<s<10$. At each outside contact at least one incident face has unit area, so $\sum w_j\lambda_j\ge1$ and $3<s<32$.

## Why the outside coefficient is fixed

Orient the other ten contacts of the two incident hexagons as in the [first step](../../opening/PHASE.md). Write $V$ for the sum of initial source voltages weighted by $x_i$. The first step changes the mean on transfer by $7/3$ there and $-1/3$ at each other contact. On each hexagon the oriented initial gradient sums to zero. Thus the sum of the other ten weighted voltages is $-2V$. At each source partner the two adjoining contacts have sum $V$ since its initial charge is fixed. Removing these four gives $-4V$ at the remaining six. The [replay](outside.py) verifies the potential equations through the boundary and checks these sums for a basis of voltage contrasts.

A shift $d$ gives second-moment slope $d\sum_i x_i v_{i,\mathrm{local}}$ since the common $d^2$ term cancels. Hence

$$
 \sum_{j\ \mathrm{outside}}s_j K'_j/18
 =(-1/3)(-4V)/36=\tfrac49 W',\qquad
 W'=\tfrac18\sum_{j\ \mathrm{outside}}s_j K'_j .
$$

Subtracting each trial's static mean before squaring erases the entire response. Each reader can use separate copies. The six marginal entropies do not represent a joint entropy.

## Finite error in replacing blank surprisal by entropy

For differential entropy $H$ in fixed instrument units, put $R=\sum p_a g_a/g-1$, $U=\sum u_a g_a/g$. The density at the reference is $g(1+\epsilon R)$. Its two-sided derivative gives
$$
 |H'-K'|=|\int g U\log(1+\epsilon R)|\le
 \frac{\epsilon}{1-\epsilon}\|U\|_{L^2(g)}\|R\|_{L^2(g)} .
$$
Indeed $R\ge-1$ and Gaussian tails dominate the differentiated integrals. Completing the square gives $\int g_a g_b/g=\exp(\mu_a\mu_b/s)$. The squared norms for weights $w=u,p$ respectively are $\sum_{n\ge1}(\sum w_a\mu_a^n)^2/(s^n n!)$. The replay uses the lower variance bound, nine terms and a geometric tail starting at $\|w\|_1^2 r^{10}/10!$ with ratio $r/11$, $r=\max\mu_a^2/s_{\min}$.

The source error is below $0.000071$ nats for the cross direction. The six weighted receiver errors together are below $0.000176$ in work units and below $0.000394$ for the zero-work control. These are analytic bounds on the computed laws, excluding sampling or calibration error. On a separate fair mixture of the two balanced signs the density is even. Changing their relative weights has odd derivative and exactly zero entropy slope. The mean still changes. [Tests](test_response.py) check this symmetry by quadrature and check visibility on two finite extensions with the original and halved field step. [Lean](Blank.lean) checks the scalar visibility identity, the voltage and exterior sums under the stated hypotheses and the slope sign.

The [Einstein stationarity theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) still requires a fixed **proper** volume and saturation at the physical reference. Neither the six gains nor the blank establish a regional modular generator with the proper spatial weights, material stress, boundary area calibration or free motion.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.blank
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.response" | diff - "$d/readings.json"
python3 -B -m "$m.outside" | diff - "$d/disjoint.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Blank.lean")
~~~
