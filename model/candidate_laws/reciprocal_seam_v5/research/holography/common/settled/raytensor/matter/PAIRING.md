# Which two preparations define the source?

**2a · A single rest question separates the pairings.** At the zero pilot, the positive intervention activates with probability $109/216$ if both copies share a fair polarization, $108/216$ for independent fair choices and $107/216$ for opposite choices. The three single-copy preparations agree on every one-copy question. With a hidden pilot address, H needs two fresh pilot signs on the [specified public interface](../PAIRS.md).

**2b · A sharp criterion.** In the calibrated product experiment the pole tensor is a positive mixture of null outer products exactly when the two repetitions share a pure polarization almost surely. The trace measures a pairing deficit. A rest clock receiving only labels and admission pilots can miss an entire pressure response.

[Calculation](pairing.py) · [Evidence](pairing.json) · [Tests](test_pairing.py) · [Signed field on the chart](README.md)

## Same marginal, different joint record

Use the [Level 202 World opening](../README.md#2a--who-compares-what), v5 job 20261216-v5-r13952-02, seed 2026120202, shot 0, fork 204. [Manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The opening is archived. The [addressed](../receipt.json) and [hidden](../pairs.json) counts are simulated follow-ups. A, C, D and B are 1600534730, 1600534731, 1600534782 and 1600534777. H at 1600534556 compares D, B or blank after each marked exposure. Bookings and repetitions supply no proper duration.

Prepare the two opposite Y inputs through the same heralded loops. Both success probabilities are $5/8$. On each local pair draw private signs $\sigma,\tau$ with probabilities $(1+c\sigma\tau)/4$ on the four outcomes. Use the conditional preparations with sign vectors $\sigma u,\tau u$, $u=(3/5,4/5,0)$. Their shots and question axes are independent given the two choices. Use a fresh sign pair with the same law for the independent stationary reference. Keep both gains, all misses and the [activation rule](../README.md#2a--who-compares-what) fixed. Fresh pilot copies at each station are independent of the signal shots.

For a general pair of private polarizations $r,t$ in the closed unit ball set $p_j=(1,j)$ as a covector. Let $A=\mathbb E[p_r\odot p_t]$, the symmetric half-sum, and $D=\mathbb E[r\odot t]$. In a cut with normal $n=(\gamma,w)$, each measured signed vector divided by gain is $b_j=w+(I+ww^t/(1+\gamma))j$. Write $D_n=\mathbb E[b_r\odot b_t]$. The measured product has conditional mean $d^2 v^tD_n v/9$ and the stationary reference mean is $d^2\operatorname{tr}D_n/54$. Thus
$$
 F_n(v)=\operatorname{tr}D_n/6-v^tD_n v,\qquad
 P_\pm(\mathrm{active}\mid v)=1/2\pm d^2 F_n(v)/36.
$$
The two active labels share this probability equally. At rest $D=c uu^t$ in the fair example. With private $v$ the unconditional labels and their joint probabilities with any **one** fresh affine pilot answer are identical for every $c$, by equilibrium centring and reflection. Two fresh answers recover $D$ by the [fourth moments](../PAIRS.md#why-two-answers-work).

## Exactly which source is affine?

At the common pole $6F_n(0)=\operatorname{tr}D_n$. By polarization of the [normal identity](../Ray.lean) this is $T(n,n)$ for
$$
 T=A-\operatorname{tr}_\eta(A)\eta,\qquad
 T_{00}=\operatorname{tr}D,\quad T_{0i}=\mathbb E[r_i+t_i]/2,\quad
 T_{ij}=D_{ij}+(1-\operatorname{tr}D)\delta_{ij}.
$$
The unsigned double-pass probability divided by $d^2$ is $A(n,n)$. Its excess over the pole reading in **every** frame equals
$$
 \tfrac13\operatorname{tr}_\eta T
 =1-\operatorname{tr}D
 =\tfrac12\mathbb E[1-|r|^2+1-|t|^2+|r-t|^2].
$$
The right side vanishes exactly for $r=t$ of unit length almost surely. Then $T=\mathbb E[p_r\otimes p_r]$, with future-normal evaluations nonnegative. Conversely any sum of null outer products has zero trace. This also bounds the probability of $|r-t|\ge e$ by twice the deficit divided by $e^2$.

The result is affine in the **joint preparation law**. It cannot be a function of the single-copy mixture alone. Even sharing a pure preparation along equally likely opposite X or opposite Y gives the same one-copy means but different pressure axes. For the fair example $T_{00}=c$, $T_{0i}=0$, $T_{ij}=c u_i u_j+(1-c)\delta_{ij}$. Only the shared case has zero trace. Positivity by itself is weaker. A mixture of opposite rays need not be a single null beam. The trace result concerns the pole only. The [continuation](../REGION.md) for shared rays has trace $21s\,\mathbb E[B^2]$ away from it.

## What a rest clock can miss

With independent choices $c=0$, $D=0$. At every station both interventions give $(1/4,1/4,1/2)$ on D, B, blank. Any fresh admission pilots conditional on that station have the same joint law with this label in both arms. By induction no sequence of questions chosen from these histories distinguishes the arms, including clocks stopped by those histories. Yet $6F_n(0)=|w|^2$ for tilted queries, giving unit pressure on each axis.

A control with **the same one-copy marginals** replaces the second scoring pilot by an independent stationary pilot in both local and reference products. The admission pilots remain matched. At rest each signal sign is fair and independent, so even the conditional product and paired activation laws agree with the preceding rest experiment. In every tilt the independent scoring pilot now has mean zero, giving zero activation difference. This changes the pilot matching rule. If that matching is certified and H has the full rest profile, $D$ and hence the pressure are fixed within the calibrated model. The blindness concerns the restricted clock record. It excludes access to preparation tags, scoring transcripts and tilted readings.

## Check on the two existing banks

The [reader](pairing.py) evaluates both pure input columns through the native gates and checks the three choices $c=1,0,-1$ on all eleven filters. At rest a common sign flip leaves the entire product law unchanged. The sharp rest counts therefore have exactly the shared fair law for the specified public reports. Under a tilt, flipping the signal corresponds to reversing the tilt and negating the signed output. Averaging the two opposite sharp tilt contrasts gives the shared fair **expectation**. This is a symmetry estimate from the sharp trials. No fresh shared-sign trial is claimed.

| Comparison | Shared, by symmetry | Independent |
|---|---:|---:|
| Pole from known zero pilot | $.99538\pm.03612$ | $.00619\pm.03612$ |
| Pole from hidden paired signs | $1.00117\pm.08696$ | $.01030\pm.08696$ |
| Z pressure | $.01452\pm.13530$ | $.98544\pm.13530$ |
| Lorentz trace | $.05503\pm.37194$ | $2.93930\pm.37194$ |

For axis $i$ take the two second-bank pole contrasts at opposite tilts, with mean $J_i$. Read $T_{ii}=(16J_i-25T_{00})/9$ using the independent first rest bank. Compute the trace width after combining the repeated rest coefficient. The [paired Bernstein calculation](../README.md#statistical-scope-and-replay) uses exponent 30 on 16 linear comparisons and the [hidden reader](../PAIRS.md) uses 29 on 14. Joint exception is below $2\cdot10^{-11}$ for the fixed comparisons, excluding calibration errors. These tests identify a pair correlation and its conditional field interpretation. They do not select a pairing convention for gravity or prove that the labels carry a pressure-sensitive clock rate.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -W error -m "$m.pairing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pairing"
~~~
