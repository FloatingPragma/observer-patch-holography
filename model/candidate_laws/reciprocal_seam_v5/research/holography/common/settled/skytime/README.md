# A written clock for the AC sky

**2a · Positive comparison.** A local AC counter produces the predicted static lapse from the charged fork's exterior opportunities. Its rule uses one new sharp question on the same neutral, one signed integer and two successive admitted primary records. It never reads the radius, a metric, a likelihood, an estimated probability or a desired clock speed. The **bare AC phase** has period four across all tested nonzero contrasts. The changing rate belongs to the chosen writing rule.

**2b · What follows.** For the [sky detector](../sky/PLAN.md) at radial contrast r, the new clock's tick rate relative to its central reference is exactly $\sqrt{1-r^2}=\operatorname{sech}(\operatorname{atanh} r)$ in the long-record limit. This realizes the relative static rate on the same instrument. The appointment frequency of identical ungated phase probes gives a different answer. Identifying the selected records with physical proper time, or the contrast with distances between stationary homes, requires additional evidence.

[Plan](PLAN.md) · [Clock](clock.py) · [Simulated records](results.json) · [Checks](test_clock.py) · [Lean algebra](Interval.lean)

## What the two homes record

Use v5 Level 202 job `20261216-v5-r13952-02`, shot 0, seed 2026120202, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [same reader](../sky/sky.py) verifies fork 204, the five oriented fields including +1 between the helpers, and the registered six-home generators. Add 1600534000 to D,B,A,C,H,J = 782,777,730,731,728,776. The archive contains a single primary. These are fresh simulated continuations with the sky preparations and independent repeats. Keep the D record and count every missed AC opportunity. No aggregate bank is treated as an ordered tape.

1. At the polar setting read A or C, with probability $(1\pm r)/2$ on admitted copies. Use the same radial axis as the independent sky comparison. After that sharp reading perform **one** AC release and ask again. From either entrance the new sign is fair. This is the transverse sign on the collapsed copy. It comes from the registered exchange.
2. Pair successive admitted trials. Give each column a running tally of A outcomes on the second question. **Write one tick and clear both tallies when the first answers disagree or the tallies agree.** Count a simultaneous trigger once. Only the difference of the tallies needs storage.

The tested polar axis is Z. For rotated checks use the sky X or Y detector and send the recorded hit to A or C according to its sign by complete transfers before the fair comparison. [Independent pulse checks](test_clock.py) include the helper routes. This assumes the specified axis is radial. At a general misaligned setting the longitudinal contrast is the projection of the radius. Preparations, isolation, pairing and the reset rule are supplied. Misses count in the primary clock, while helper exposures are separate apparatus costs.

## Why the square root appears

The probability d of disagreement in a pair is $(1-r^2)/2$. Separately, the difference of fair tallies makes steps −1,0,1 with probabilities 1/4,1/2,1/4. Let T be pairs until the next tick. Avoiding a return to zero through n pairs has probability $\binom{2n}{n}/4^n$. Indeed the difference equals half a simple symmetric walk at even steps. That walk returns only at even steps, and reflection after the first hit gives the stated count. Equivalently the generating series of visits to zero is $(1-z)^{-1/2}$, whose reciprocal is one minus the first-return series. Independence gives
$$
 \Pr(T>n)=(1-d)^n\binom{2n}{n}/4^n,
 \quad \mathbb E T=d^{-1/2},
 \quad \nu_{\rm pair}=\sqrt d,\quad
 \nu_{\rm primary}=q\sqrt d/2.
$$
Here q is the AC admission probability. At $d=0$ the mean is infinite and the limiting rate vanishes. [Lean](Interval.lean) checks the equivalent first-return algebra. With $t=1-d$, return generating function F and one-step passage function h, conditioning gives $F=t(1+h)/2$, $h=t(1+2h+h^2)/4$. Eliminate h to obtain $(1-F)^2=d$, with $1-F=d\,\mathbb E T$.

At fixed q divide by the independently observed central clock. For transverse Fisher coefficient $I_T=q$ and radial coefficient $I_R=q/(1-r^2)$ the prediction is $\nu(r)/\nu(0)=\sqrt{I_T/I_R}$. Changing q without accounting for it changes the raw comparison.

| AC admission | Independent Fisher forecast | Ticks per accepted pair, relative | Ticks per primary, relative |
|---:|---:|---:|---:|
| 1/4 | .80030 | .80016 | .80053 |
| 1/2 | .79964 | .80177 | .80189 |
| 3/4 | .80006 | .80045 | .80078 |

The forecast uses the [separate sky counts](../sky/sky.json) at $r=.6$. Each fresh clock bank has $2^{20}$ pairs. The additional $r=.8$ bank gives .60132 relative to the analytic centre. The X and Y controls at .6 give .79921 and .79846. These are computed comparisons on repeated preparations.

**Finite uncertainty.** For $a=\sqrt d>0$ the generating series of tick probabilities $u_n$ including a tick at zero is $\sqrt{1-(1-d)z}/(1-z)$. The coefficients decrease to a and $\sum_{n\ge1}(u_n-a)=B=(1-a)^2/(2a)$. Thus M pairs give mean count between $Ma$ and $Ma+B$. For $0<i<j$, the joint tick probability is $u_i u_{j-i}$. Summing the resulting covariance bounds gives variance at most $(Ma+B)(1-a)/a$. At .6 the standard deviation is at most 675 ticks, or .00091 relative to the analytic centre. This bound is for one clock bank. The independent reference, missed-primary counts and Fisher estimate also fluctuate.

## What the clock choice costs

* Disagreement alone gives .64 at .6. Removing the running memory and comparing just the current pair of transverse signs gives .88. Bare AC measurements on fresh unmarked stops give $P(A\mid n)=(1+r\cos(n\pi/2))/2$. At .6 and .8 the amplitudes change and the period stays four.
* Cap the absolute tally at m by writing a tick there too. The exact pair rate becomes $a/\tanh(m\operatorname{atanh}a)$, with limit $1/m$ at zero. Indeed the interrupted hitting transform on $0\le j\le m$ obeys $W_j=t(W_{j-1}+2W_j+W_{j+1})/4$ with both boundary values one. Its solution is $\cosh((2j-m)\operatorname{atanh}a)/\cosh(m\operatorname{atanh}a)$. Substitute $F=t(1+W_1)/2$. The excess is at most $1/m$. At .6 a cap of 16 gives .5656854263 against .5656854249. The checks invert the finite transition matrix independently.
* No fixed finite-state time-homogeneous counter driven by these independent binary records, with fixed transitions, fixed output weights and fixed initialization, has the exact square-root rate over an open interval. Its transition probabilities are polynomials in r. On each interval of fixed recurrent classes the hitting probabilities and invariant means solve finite linear systems and are rational functions of r. A rational square cannot have a simple zero at ±1. This lower bound concerns this counter class. A finite tape still gives a finite clock reading and the explicit errors above.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skytime
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skytime.clock
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Interval.lean")
```
