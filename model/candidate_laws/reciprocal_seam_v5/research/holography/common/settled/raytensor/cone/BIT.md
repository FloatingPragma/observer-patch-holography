# One sign recovers the source term missed at rest

**2a · A single extra record suffices.** D matches a sign from the reference preparation to H's public mark. On the independent fair mixture, the readout for the proposed pressure contribution is **1.49962 ± .00427** in source units. The independently tilted measurements give **1.51691 ± .23644**. H's original rest alphabet alone gives exactly the same distribution for both interventions. This result identifies a source comparison. It supplies no physical clock or gravitational coupling.

[Plan](BIT_PLAN.md) · [Finite probability calculation](bit.py) · [Matched counts](bit.json) · [Tests](test_bit.py) · [Clock implications](README.md) · [What changes if the pair shares a sign](../matter/PAIRING.md)

## What D and H can compare

Use the [same paired preparation](../README.md#2a--who-compares-what) in v5 World, Level 202 job `20261216-v5-r13952-02`, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. These are aggregate simulated follow-ups on separate copies after the two opening heralds. Use the full stationary proposal supply, before any receiving aperture. Count every later miss. D (1600534782) can keep a sign of the reference score by comparing the two questions that gave it. H (1600534556) records D, B or blank. An agreed opportunity index matches the reports. Do not disclose either pilot address, controller setting per trial or score magnitude to the decoder.

Write $Y$ for the product of the two signal and pilot comparisons at a common setting and $Y'$ for the independent equilibrium reference. With $d$ the filter gain, $E$ the unsigned response and $B_0=|b|^2$ the squared signed response, both scores have
$$
 \mu=\mathbb E Y=d^2 B_0/54,\qquad m=\mathbb E Y^2=d^2 E^2 .
$$
These equalities use the independent repetitions of this preparation. The [shared-polarization variant](../matter/PAIRING.md) has its own moments. The reference is independent of the local score. Keep the activation rule unchanged,
$$
 \Pr(A=1\mid Y,Y')=\tfrac12\pm (Y'-Y)/4 .
$$
H's two active labels are still fair. D records the sign $Z$ of $Y'$ and uses an independent fair sign on a miss. Thus $\mathbb E[Z\mid Y']=Y'$. D does not read whether the controller used a positive or negative intervention.

The two banks give
$$
 \mathbb E Z=\mu,\quad
 L=2(\mathbb E_+[AZ]-\mathbb E_-[AZ])=m-\mu^2,\quad
 B_0=54\mu/d^2,\qquad E^2=(L+\mu^2)/d^2 .
$$
The second identity follows by averaging $Z(Y'-Y)$. Symmetrizing the signed active marks gives $\mathbb E_+[AZ]+\mathbb E_-[AZ]=\mu$, so even the blank tags can be omitted if this version of the estimator is separately calibrated. The count experiment keeps them. The [cone equation](CONSTRAINT.md) needs
$$
 U=\tfrac12(3E^2-B_0)
$$
for its trace-reversed normal component in the chosen source units. This is the density **including** the pressure correction. No direction fit enters this calculation.

## A check on the strength of activation

Keep the independent scores and fair sign on a miss. Allow the controller to use $\Pr_\pm(A=1\mid Y,Y')=1/2\pm g(Y'-Y)$ for unknown $g\ge0$. Require the rule to give probabilities on both opposed score pairs. Then $g\le1/4$. The same observed difference now gives
$$
 L=4g(m-\mu^2),\qquad
 \frac{L}{4(1-\mu^2)}\le g\le\frac14
$$
when $|\mu|<1$, since $m\le1$. In particular $L=1,\mu=0$ forces both $g=1/4$ and $m=1$. With $\hat L,\hat\mu$ and the joint widths $e_L,e$ below, replace the numerator by $(\hat L-e_L)_+$ and $|\mu|$ by $(|\hat\mu|-e)_+$ in the lower bound. This uses only D and H's matched counts. The filter gain and unsigned success probability are withheld.

| Rest preparation | Admissible activation interval from this bound |
|---|---:|
| Sharp | .2498008 to .25 |
| Independent fair mixture | .2498354 to .25 |

The experiment uses a programmed quarter coefficient. These intervals check its recovery within the stated family. Away from saturation the joint table alone can leave the coefficient undetermined. At $\mu=0$, $(g,m)=(1/8,1)$ and $(1/4,1/2)$ give exactly the same table on each intervention. The source estimates above use the calibrated quarter coefficient.

## A decision the native record leaves open

Let an additional reader count an opening with probability
$$
 G_\lambda(A,Z)=\tfrac12[1+\lambda(2A-1)Z],\qquad -1\le\lambda\le1.
$$
It can mix agreement and disagreement of the two signs with an independent coin. The population opening fractions are $1/2\pm\lambda L/4$. On the same fair-mixture counts the agreement rule gives .750009 and .250000 on the two banks. Disagreement gives .249991 and .750000. An independent fair coin has mean .5 on both. None changes any D or H record.

For $L>0$, agreement uniquely maximizes the positive difference among all binary decisions on these six answers, including randomized ones. The positive-minus-negative table is $L/8$ times the rows $(-1,-1,2)$ and $(1,1,-2)$ in sign order $-,+$. Every entry has a strict sign, so a maximizer keeps exactly the positive entries. The [test](test_bit.py) also checks all 64 deterministic decisions. Maximizing discrimination is an extra choice. The native records supply no reason to count these openings as clock ticks, assign a duration to each one or equate their frequency with proper area.

## What is minimal here?

On the independent fair mixture at rest $d=E=1$ and $b=0$. Both scores are then fair signs even conditional on the pilot addresses. Given any old address, let all admission questions act on fresh matched copies independent of the two scores. Both interventions return exactly the same conditional law of D, B, blank, namely $(1/4,1/4,1/2)$. No gate on those independent pilots, no retention of their settings or rejection counts, and no adaptive sequencing of these fresh trials can distinguish the two interventions. This follows by conditioning successively on the common transcript. The exclusion is for these rest inputs. A tilted preparation or access to the actual scoring copies is a different experiment.

With $Z$ visible, the probabilities of $(Z=-1,\text{blank})$ become $3/8$ and $1/8$ on the two banks. The joint variation distance is $1/2$, giving a single-offer decision with success $3/4$ at equal priors. Both individual marginals remain unchanged. Thus a binary tag is minimal in alphabet size among extensions of this interface that distinguish the interventions. The comparison uses a real recorded score from the preparation. H has no such tag in the original journal.

This distinction also matters for entropy. At the reference the tag is independent of H. Its marginal is unchanged by the intervention. The first derivative of the joint Shannon entropy therefore equals the derivative for H alone, even when the correlation changes at first order. For the mixture the first derivative is zero. A tag can reveal a nonzero pressure contribution without changing the first-order pooled entropy.

If the checker keeps $Z$ privately on blank only, distinguish the [two available exterior answers](../unitscale/README.md) from their realized entropy. For the fair mixture the tag on blank is fair at reference. On the two finite interventions its probabilities are $(3/4,1/4)$ and the reverse. Its conditional entropy contribution per offer drops from $1/2$ to $H_2(1/4)/2=.405639$ bits even though the two possible completions remain available. On the sharp input even the reference has $\Pr(Z=+1\mid\mathrm{blank})=55/108$. An independent fair blank letter is a different preparation.

## Finite test

| Input at rest | $L/d^2$ | $B_0$ | $E^2$ | $U$ | From seven earlier views |
|---|---:|---:|---:|---:|---:|
| Ray | .99954 ± .00068 | 1.00046 ± .00649 | .99989 ± .00069 | .99960 ± .00428 | .99308 ± .23644 |
| Independent fair mixture | 1.00002 ± .00068 | .00083 ± .00649 | 1.00002 ± .00068 | 1.49962 ± .00427 | 1.51691 ± .23644 |

For the ray with the tag independently reassigned, $L/d^2$ is −.000016 ± .000680 while $B_0$ stays near one. This control fails the signal identification. The control entries in [bit.json](bit.json) after the first two estimates are the outputs of applying the invalid shared-event decoder to that control. They have no stress interpretation. All eleven filters are checked, including reversed XY.

There are $n=\lceil2^{31}/d^4\rceil$ virtual opportunities per intervention. The inputs to the sampler are rational probabilities from the verified terminal intensities. Average the two complete sign banks to estimate $\mu$ with error $e=\sqrt{31/n}$. For the difference $L$ use $e_L=4\sqrt{62/n}$, then propagate $\mu^2$ by $2|\hat\mu|e+e^2$. The union bound for these sampling errors is $6\cdot33e^{-31}<7\cdot10^{-12}$. The seven-view intervals use the earlier independent receipt and its own uncertainty. No interval covers physical calibration errors.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.cone
.venv/bin/python -B -W error -m "$m.bit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_bit"
~~~
