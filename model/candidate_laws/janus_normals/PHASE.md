# Can a single angle explain both replies?

**Janus Normals · return service · 2a and 2b.** A proposed clock can reuse the same random angle on both comparisons and predict the two endpoint means exactly. It makes a different prediction when the other neighbour discloses its question. The final law remains open.

[Plan](PHASE_PLAN.md) · [Reader](phase.py) · [Counts](phase.jsonl) · [Checks](test_phase.py) · [Earlier return](RETURN.md)

## A rival that passes the endpoint test

Home 0 on the 80-home chart has its first signed answer $p$ and the incoming $v$ from home 8. Home 3 asks $q$. Home 8 receives the last answer $t$. Use the [same disjoint panels](RETURN_PLAN.md), using one copy of each trial. Work in the $e,f$ coordinates of the earlier experiment, and write $z=1/2+ih\tan(\pi/5)$ for its transverse multiplier.

In the rival, draw two unit complex numbers $U_1,U_2$ before the fresh questions. Their distribution may depend on the input pair. Each acts by rotation in that plane, keeping the component on $p$. At each question give the calibrated verdict probabilities on the rotated input and reset to the signed answer. Use independent uniform requests. These are assumptions of a competing explanation. The actual repair uses the two tie planes and never draws an angle.

For the first and second transverse means, the rival needs $\mathbb E U_1=z$ and $\mathbb E[U_2U_1]=z^2$. Both hold for independent draws of mean $z$. They also hold when **both steps reuse the same angle**. Put $\rho=|z|$, $\phi=\arg z$ and $\cos\beta=(\rho-1)/2$. Draw once from
$$
 \phi-\beta,\quad\phi,\quad\phi+\beta
 \quad\text{with probabilities}\quad
 \frac{1-\rho}{3-\rho},\quad\frac{1+\rho}{3-\rho},\quad\frac{1-\rho}{3-\rho}.
$$
Substitution gives first and second moments $z,z^2$. Even the ordinary reply probabilities at each fixed final request agree when the intermediate record is entirely hidden.

## Reveal the question, keep its answer hidden

Write $\xi=q\cdot e+i q\cdot f$, $w=t\cdot e+i t\cdot f$, $a=q\cdot p$, $b=p\cdot v$, $s=2/\sqrt5$. With the two angles and $q$ fixed, the expected signed intermediate outcome along $q$ is $ab+s\operatorname{Re}(\bar\xi U_1)$. The final uniform measurement divides the rotated mean by three, giving
$$
 \mathbb E[w\mid U_1,U_2,q,p,v]=
 \tfrac13\xi U_2\left(ab+\tfrac s2(\bar\xi U_1+\xi\bar U_1)\right).
$$
Multiply by $\bar\xi^2$ and average over $q$. Fivefold symmetry about $p$ kills the terms of azimuthal orders one and two. The remaining fourth moment is $\mathbb E|\xi|^4=(5/6)s^4=8/15$. Thus
$$
 \mathbb E[\bar\xi^2w]=\frac{4s}{45}\mathbb E[U_2\bar U_1].
$$
In the paired service the response on each measured input is the [same mixture of rotations](PAIRED.md#what-rotates). Its two comparisons have independent fresh draws. This supplies a representation giving the right side with $|z|^2$. Reuse of any single angle gives 1 in place of $|z|^2$. Unlike the endpoint score, this reading sees the phase **difference**.

## Fresh releases

Home 0 and home 79 agreed on every delivered collection from 9,216 fresh 80-home releases. Each full book matched independent Python settlement. The counts below are the oblique pairs in the disjoint panel, counted once. The common angle predicts 0.079505 in the real component. Both rivals predict zero imaginary component. The component widths cover all six means simultaneously at 95 percent in the independent draw model and include rounding.

| Hand | Pairs | Real | Imaginary | Half-width | Predicted real | Minimum unequal fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| +1 | 61,525 | 0.064370 | −0.000453 | 0.009552 | 0.061844 | 0.035 |
| −1 | 61,349 | 0.060094 | −0.003931 | 0.009566 | 0.061844 | 0.061 |
| 0 | 61,512 | 0.018935 | −0.000150 | 0.009553 | 0.019876 | 0.320 |

The paired predictions pass all six comparisons. The equal-angle prediction misses the real component in every hand.

For an unknown joint angle law write $m$ for the measured real mean and $d$ for its half-width. Since $1-\operatorname{Re}(U_2\bar U_1)\le2\,1_{\{U_1\ne U_2\}}$, the proportion with different phases is at least
$$
 \max\left(0,\frac{1-45(m+d)/(4s)}2\right).
$$
These are statements about the specified rivals. A mixture of two distinct one-step angle distributions with the same first moment, sampling independently from the chosen distribution for both steps, can conceal a common variable. Even agreement with $|z|^2$ cannot prove independence. The records do not distinguish full extra turns or calibrate time spent waiting.

## Replay

Set KERNEL as in the [first experiment](RESULTS.md#replay). The rows use the [same alignment](SETTINGS.md#replay) and include a digest of every full line before alignment.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals
d=model/candidate_laws/janus_normals
python -B -m "$m.phase" "$KERNEL" | diff "$d/phase.jsonl" -
python -B -m "$m.phase"
python -B -m pytest -q "$d"
~~~
