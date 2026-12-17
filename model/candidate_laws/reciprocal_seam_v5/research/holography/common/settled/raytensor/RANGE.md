# What the longitudinal signs select

[The confirmation experiment](affinity/README.md) tests a different aperture. Its three independent sign comparisons agree with powers of a renewal mark. The [central curvature result](coincidence/CENTRE.md) retains a separate comparison with unconstrained physical ranges.

**2a · The longitudinal statistical ruler selects the conformal response.** H's mean log-length slope over six directions at $R=3/4$ was **−.001985**, with simultaneous count interval $[-.002916,-.001053]$. The sign and blank counts use the [measured renewal ratio](transverse.json). At the same source exposure, changing the sign calibration while leaving every blank count untouched moves the response to −.012027.

**2b · This particular reader fails the accepted-action prediction of −.033643.** Taking its sign calibration as a physical length law, together with the specified duration, source ledger and gravitational coupling, is inconsistent with the [accepted-action completion](COMPLETION.md). A physical observer's independent light ranges and material lengths may respond differently. This is a test of one comparison rule.

[Plan](RANGE_PLAN.md) · [Reader](longitudinal.py) · [Counts](longitudinal.json) · [Tests](test_longitudinal.py) · [Original metric rule](../sky/METRIC.md) · [One-exposure test](LOCAL.md)

## What the observer compares

Use the [v5 World registration](SCREEN.md#2a--one-event-for-every-shared-reading), Level 202 job `20261216-v5-r13952-02`, shot 0, fork 204. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The archive supplies the opening. Everything below is simulated follow-up.

1. Fix the rest ray $b=(3/5,4/5,0)$. At each receiving position $y=\pm R e_i$ let H use the [two-sign gate](UNIFORM.md) on the hidden pilot paired to D/B/blank. The conditional count generator sums over the hidden program. Average admission is $7/32$, including misses. The two interventions give active fractions $1/2\pm q_y/36$ per success, with $q_y=F_b(y)/28$. The generator obtains these by the [paired law](pairs.py) and the compiled gate.
2. Apply the [odd/even exposure](LOCAL.md) and stop on reaching a signed tally of $\pm4$. A vacancy adds zero. The finite transition matrix gives both exit probabilities and costs. Each decision needs about 32 accepted offers, or about 146 raw proposals. These are expected costs. There is no sampled global elapsed time. As in the transverse test, mix the exit with a fair answer using the measured ratio $62{,}780{,}734/94{,}899{,}672$ from A,C. Call the opening probability $Q$.
3. At that same local shutter setting compare independent polar probes of signed means $m=R-1/8,R,R+1/8$. Orient the sign outward. The three answers have probabilities $Q(1+m)/2,Q(1-m)/2,1-Q$. These means can be prepared by randomizing the two sharp signs. The choice of polar means is an input calibration. No displacement of a free probe is implied. As a control reverse the sign with probability $1/8192$ on the positive intervention alone, using the same blanks.

For a linear conditional mean $m(x)$ the Fisher information per completed survey in the longitudinal coordinate is
$$
 I=Q\frac{m'(R)^2}{1-m(R)^2}.
$$
This follows by summing the squared derivatives divided by the three probabilities. If the aperture also varies along the surveyed family, its extra term $Q'^2/[Q(1-Q)]$ has zero first variation about the constant reference $Q=1/2$. Thus assigning the same polar coordinate to all directions in [the full Fisher prescription](../sky/METRIC.md#2b--from-the-three-recorded-means-to-a-ball) picks a conformal first variation. The sign control deliberately changes the assignment.

Take $m$ from the central conditional rate, $m'$ from the outer difference divided by $1/4$ and $Q$ from the central nonblank fraction. The measured log-length secant is $18\log(\sqrt{I_+}/\sqrt{I_-})$. Interventions are separated by $1/18$ in normalized units. All six axes have equal weight.

## What would distinguish the geometries

Let $s=\sqrt{1-R^2}$. In the [metric family](COMPLETION.md) the registered half variation on the unit radial tangent adds $2(\alpha-1)s R^2(b\cdot e_i)^2/7$ to the angular slope. Therefore
$$
 \overline{k_{\chi\chi}}=\frac{s|b|^2}{42}\big[1-2R^2+4(\alpha-1)R^2\big].
$$

| Rule | Predicted derivative |
|---|---:|
| Full polar sign calibration, $\alpha=1$ | −.00196856 |
| Accepted action, $\alpha=1/(3\pi)$ | −.03364305 |
| Original action, $\alpha=28/(3\pi)$ | +.06786837 |
| Pure change of coordinates, $\alpha=0$ | −.03740273 |

The finite secant from the actual clock ratio and exit law is −.00196889. For each site one can evaluate it directly by replacing $Q$ with $1/2+\hat s(p^4/(p^4+(1-p)^4)-1/2)$ at the two activation probabilities $p$. The sign control multiplies $m$ and $m'$ by $t=1-1/4096$ on the positive side. Its predicted extra slope is $18\ln t + 9\ln[(1-R^2)/(1-t^2R^2)]$. Its measured interval $[-.012958,-.011096]$ contains the resulting −.012012. The table concerns first derivatives. Exclusion for this reader follows from the analytic Fisher derivative itself. Finite samples check the secant of that detector. They cannot exclude arbitrary higher-order models from endpoint values alone.

There are $2^{44}$ virtual completed surveys per setting, sampled in aggregate. For $N$ such surveys give the central opening probability error $\sqrt{29/(2N)}$. Conditional on $m_0$ nonblanks at a given offset, give its signed mean error $\sqrt{58/m_0}$. Apply worst endpoints through the positive difference slope and log formula. The simultaneous count exception is at most $2\cdot6\cdot3\cdot4e^{-29}<4\cdot10^{-11}$. No independence between the control and primary banks is needed. These intervals condition on the clock tape and supplied polar calibration. See [the clock bounds](LOCAL_ENTROPY.md#aperture-and-ticket) for renewal uncertainty.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.longitudinal"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_longitudinal"
~~~
