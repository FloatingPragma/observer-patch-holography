# What the clocks can and cannot distinguish

[Duet Transit](README.md) is a small experiment. The final law remains open. All probabilities below refer to its supplied comparisons on the twenty-home sphere.

## 1 · Substrate

The paid launch at 5 occupies one memory. Let $\Pi_i$ select the five slots at home $i$. Use the [two reflections](../duet_paid/THEORY.md) with no spare posts after the debit. Write $U=SR$ for one exchange and $q_i=\|\Pi_i U^t v_5\|^2$ for the probabilities at the survey. The calculation uses the contacts forced by the visit lists. The simulator executes every reflection and exchange.

An upper hand with no spare reserve is ready with probability $p=\exp[(3+\sqrt5-6)/32]$. One half changes this to $p'=p\exp(-1/64)$. In the survey at home $i$ use the empty and occupied amplitudes on $I-\Pi_i$ and $\Pi_i$ respectively. For ready the two amplitudes are $\sqrt p\,e^{-i\log p}$ and $\sqrt{p'}\,e^{-i\log p'}$. For wait take the positive square roots of the complementary probabilities. The squared operators sum to the identity. The relative phase across the two subspaces is part of the new comparison rule. Measuring the two ready rates alone cannot fix it.

Here all hands stay on the upper ray. No pentagon can pay and no other contact intervenes. All these answer operators commute. Thus the product in face order equals the product grouped by home. The [execution](flight.py) samples each answer conditional on those already drawn in the grouped order. It retains each home's replies in their own face order. It batches identical preparations because the half returns to 5 before each launch and all other inputs agree up to irrelevant hand phases. These reductions would require a new check in a sector where a face could pay or a hand could rotate.

## 2a · Observer measurements and effective fields

For $k_i$ ready replies out of $m$ at each home, divide out the common empty amplitude. The remaining factors and the likelihood relative to the empty survey are

$$
a_i=(\sqrt{p'/p}\,e^{i/64})^{k_i}
       \left(\frac{1-p'}{1-p}\right)^{(m-k_i)/2},
\qquad Z=\sum_i q_i |a_i|^2 .
$$

The resulting amplitude on home $i$ is multiplied by $a_i/\sqrt Z$. The likelihood is also exactly that of choosing one home with probabilities $q_i$ and changing its ready rate for the survey. Consequently the **total** has the distribution of a sum of $19m$ independent Bernoulli draws at $p$ and $m$ at $p'$, for every normalized input. This holds even when replies at different homes are correlated. Every setting has the same total distribution. Repeating this survey more accurately cannot supply an energy dependent total.

Let $x$ be the mean active ready fraction. Report $20(p-x)/(p-p')$ in units of the stationary deficit of one half. Two such deficits would give two in the linear response convention. Two halves stacked at one home under the exponential rule would give $1+\exp(-1/64)$. Both exceed the upper bounds in the three resting groups. The calibration uses separate stationary counts at 5 and elsewhere.

For observed fraction $y$ and $N$ answers, keep candidate means $z$ with $N D_{\rm Bern}(y\Vert z)\le\log(2J/0.01)$. Indeed the log moment generating function of independent Bernoulli draws at fixed average rate is maximized at equal rates by concavity. Apply the two one-sided bounds and a union bound over $J$ comparisons. Use $J=39$ for three rates on twelve flight panels and their pool. The denominator stays positive on each box. Extremes of this linear fractional quantity occur at corners.

### The continuous inverse

Fix $h=\exp[(3+\sqrt5-14)/32]/256$. The local vector has three entries $\sqrt{h/3}$ and two idle entries $\sqrt{1-h}(\cos\theta,\sin\theta)$ for $0\le\theta\le\pi/2$. Let $P$ average the three neighbours. Compressing $S$ to the local launch vectors gives $(1-h)\cos(2\theta)I+hP$. On the constant mode,

$$
\cos\omega=1-2(1-h)\sin^2\theta,\qquad
\mu=\frac{2\sin(\omega/2)}{\sqrt h}.
$$

[The inverse](bands.py) recovers the survey probabilities with the [projected recurrence](../duet_paid/THEORY.md). No detector at collection enters. For each group fit one angle on each of the two independent blocks using the grid and refinement in the [plan](BANDS_PLAN.md). Let $\ell_b$ sum $\log Z$ on block $b$. Under any tested angle the statistic

$$
E(\theta)=\tfrac12\sum_{b=0}^1
\exp\{\ell_b(\hat\theta_{1-b})-\ell_b(\theta)\}
$$

has mean one. For each summand condition on its training block and sum the predicted probabilities on the other block. Markov's inequality at 300 and a union bound give 99% simultaneous coverage for three groups. This calculation assumes fixed calibrated probabilities, independent releases and the specified family. The estimator need not find a global maximum.

To cover the intervals between grid points, fix a delay and block. The log likelihood in $q$ is concave. At the interval centre take its gradient $g$ and bound its increase by $g\cdot\Delta q$. Write $d=\max g-\min g$. This linear functional is an expectation of a diagonal operator which after centering has norm $d/2$. The reflection is conjugated by an idle rotation with generator norm one. The first and second derivatives of $U$ therefore have norms at most two and four. The product rule including the launch bounds the derivatives of the normalized wave by $B=2t+1$ and $B^2$. The expectation has derivatives bounded by $dB$ and $2dB^2$.

On an interval of radius $\rho$ the increase is at most $d\min(1,B\rho)$. Linear interpolation between the two endpoints also bounds it by the larger endpoint change in the linear functional plus $dB^2\rho^2$. Use the smaller upper bound for each delay. This gives a lower bound on $E$. Subdivide unless $\log E$ exceeds $\log 300$ by more than 0.001 throughout. Include every surviving interval at width $\pi/2^{23}$. The margin guards against rounding. The implementation uses floating point with independent direct checks and has no certified rounding bound.

## 2b · Observer comparison

For the uniform release write $u$ for the positive direction spread equally over all homes. The plane of $u,Su$ is invariant. Since $Ru=u$ and $RSu=2\cos\omega\,u-Su$, the evolution is a rotation through $\omega$. The negative sign probability at delay $n$ is $\sin^2(n\omega)$, including the zero limit. Each terminal clock operator commutes with the sign. Summing the joint measurement over replies leaves this marginal unchanged.

The [comparison](compare.py) inverts two-sided exact binomial intervals on every monotone branch in $[0,\pi]$, including the reflected phase. The eighteen sign counts and nine new clock fractions share $J=27$ comparisons. Intersect the converted sign intervals with the earlier clock sets. The union bound on the two error budgets is 0.02. For each nonnegative source interval $[l,u]$ and positive rest interval $[a,b]$ the possible proportionality factors range from $l/b$ to $u/a$. Take unions before intersecting across settings. Keep zero and unbounded possibilities. Inconsistent input bands give no test. The two positive settings already have disjoint factors in both frequency conventions.

### Echo and continuation

A reversal tests the original positive direction at 5. Its conditional probability is $|\sum_i q_i a_i|^2/Z$. Averaging over a survey multiplies every cross term between distinct homes by

$$
G_m=\left|\sqrt{pp'}\,e^{i/64}+\sqrt{(1-p)(1-p')}\right|^{2m}.
$$

There are $m$ factors at each of the two homes with conjugate phases. Hence the mean echo is $G_m+(1-G_m)\sum_i q_i^2$. The [earlier payment calibration](../duet/openwave/radar/VOLUME.md) gives 39,740 immediate approvals in 42,312 requests. With the supplied ratio $p'/p$, their product estimate gives 0.976731 and 0.961588, against 0.976428 and 0.961302 from the pooled stationary marks. Its two predicted values of $G_m$ are 0.95417 and 0.68706. The [test](test_transit.py) makes the payment forecast before reading the final captures.

For a separate forecast without a graph, split the first 1,024 active surveys into two groups of 512. In each, subtract each home's ready fraction from the average and divide by the measured stationary difference. With true rates this estimates $q_i-1/20$. Add $1/20$ to the inner product of the two vectors to estimate $\sum_i q_i^2$. Retain estimates outside the physical range. Substituting estimated rates in this nonlinear forecast can bias it. The simultaneous return intervals use $J=12$ and cover the true echo probabilities under the sampling model. They do not certify the fitted calibration.

For continuation the [reader](decode.py) propagates the twenty columns $U^t\Pi_iU^t v_5$ and combines them with the same normalized factors before squaring and summing by home. Removing interference squares each column separately. A device that stores the intermediate marks and explicitly generates the same conditional outcomes remains indistinguishable by this test.
