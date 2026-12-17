# D times a pulse returning through complementary openings

**2a · First detection.** At fork 204, D releases one neutral to A. The first successful return is random. From two complementary openings, D's mean difference of clock readings is exactly $2\operatorname{atanh}r$. The clock only sees missed rounds and fresh local signs. There is no radius tag or prescribed wait.

**2b · Physical interpretation.** This recovers the proposed optical distance as a **differential detection delay**. Both settings admit a return in the first round at every interior contrast tested. The delay comes from the failed attempts and the receiver's way of writing the time. A single null flight and a stationary proper clock remain separate physical hypotheses.

[Single continuing clock](SHARED.md) · [Plan](PLAN.md) · [Replay](flight.py) · [Receipts](results.json) · [Independent checks](test_flight.py) · [Identities](FirstDelivery.lean)

## A pulse the receiver can follow

Use [the v5 World opening](../../../../../openwave/world/FORK.md), job `20261216-v5-r13952-02`, seed 2026120202, Level 202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1600534000 to D,B,A,C,H,J = 782,777,730,731,728,776. D's sharp primary outcome supplies a single neutral. The [sky registration](../sky/sky.py) checks all six seats, seven receiver reports and oriented fields. These are prepared continuations on matched copies. They use the same finite pulse operators as the [swap experiment](../echoport/README.md).

1. Starting with the recorded D placement, use complete transfers to deliver the neutral to A. D opens a new elapsed-time record at launch. On the near triple A,B,D perform the selected word and the [signed exchange analysis](../sky/balls.py). The positive ports are D,B,C. The complementary ports are A,H,J, including the empty spectator J.
2. D tests the three designated ports in turn by a fixed permutation to D, a sharp D read and its inverse on a miss. No position is read inside a permutation. A hit ends the trial. After three misses record a failed round. Locate the remaining neutral sharply and transfer it back to A. The same one-stock signal is conserved throughout. Each reset restores the original electric readings since neutral and vacancy both carry zero charge.
3. For each failed round D draws a fresh mark. Write a tick if the mark exceeds all marks since launch. A separate matched DB copy supplies fair bits by repeated single contacts with sharp position reports. The conditional probability is one half from either position. D can compare two binary expansions by reading only to the first differing bit. The replay uses 64-bit marks. Count the terminal answer separately. Adding one tick for it on both arms cancels in the difference.

The port choices, repeated opportunities, sharp reads, comparison copies and record rule are supplied. This is a receiver clock that resets at emission. Its ticks are sparse as an interval grows. The [stationary oscillation test](../redshift/README.md) uses a different clock.

## An exact stopping law

The verified projectors give success probability $p_\pm=(1\pm r)/2$ in each round. The receiver uses neither probability to write time. For a shutter of success p the chance of n misses then a hit is $p(1-p)^n$. Conditional on n misses, inserting the jth independent continuous mark in its sorted prefix gives independent uniform ranks. D's tick indicators therefore have probabilities $1/j$. For tick count T the generating function is
$$
 \mathbb E z^T=\sum_{n\ge0}p(1-p)^n\prod_{j=1}^n(1+(z-1)/j)
 =p^{1-z}.
$$
Thus D reads a Poisson count of mean $-\log p$. For independent opposite trials with $\Delta=T_- - T_+$,
$$
 \mathbb E\Delta=\log(p_+/p_-),\qquad
 \operatorname{Var}\Delta=\log4-\log(1-r^2).
$$
The half-difference predicts the [held echo fraction](../echoport/README.md) $\tanh^2(\mathbb E\Delta/2)$. The variance predicts the [independent relative writing rate](../skytime/README.md) $2\exp(-\operatorname{Var}\Delta/2)$. The [Lean identities](FirstDelivery.lean) check the logarithm algebra. At a closed port $p=0$ the pulse never arrives.

**A clock calibration independent of the geometry.** Require an additive *mean* waiting cost under two independent tests in series, both of which must pass in one round. The first miss earns one tick. Among clocks using only the miss history and independent private draws these conditions uniquely fix the mean contribution of miss j at $1/j$. Indeed $W(p)=\sum_{j\ge1}b_j(1-p)^j$ with $b_j\ge0$, and $W(pq)=W(p)+W(q)$ forces $W(p)=-c\log p$ by monotonicity. The first coefficient fixes c=1. Coefficient comparison gives the claim. Additivity is an instrument calibration. It does not follow from the release law alone.

## Held checks

Each opening uses 65,536 simulated trials. Standard errors use the exact variance above. The first two columns are independent of observed clock means. The last column counts every failed round as a tick instead.

| Word | Predicted half-difference | D reading ± standard error | Every miss |
|---|---:|---:|---:|
| 0 | 0 | −.00379 ± .00230 | −.00921 |
| 01 | .97296 | .97309 ± .00291 | 3.41720 |
| 0101001 | .68344 | .68551 ± .00264 | 1.84266 |
| 0001011 | 1.35403 | 1.35558 ± .00329 | 7.49490 |

* With a position read before analyzing 01, the clock gives .25769 and the signed contrast falls from .75 to .25.
* Require consecutive passes through 01 and 0101001 on one signal. After a first pass send D back to A before the second test. One failed composite round earns at most one tick. The negative opening gives 3.66544 against summed separate means 3.67982. The positive gives .35953 against .36263. Ordinary miss counting gives $(1-p)/p$ and fails this additive test.
* The smallest tested success probability, including the serial trial, exceeds .025. The expected number of within-trial tied pairs of 64-bit marks is bounded by $((1-p)/p)^2/2^{64}$. Across twelve banks the chance of any tie is below $7\,10^{-11}$. The reader also checks ties with the incumbent.

**Single-use obstruction.** If r enters only in a single polar preparation with probabilities $(1\pm r)/2$, even an adaptive detector with private randomness has a distribution affine in r by conditioning on that hidden binary choice. Every integrable mean time is then affine, and conditioning on a later acceptance gives a ratio of affine functions. Neither can equal $\operatorname{atanh}r$ on an interval. Even without conditioning, a common offset and rate fail on the three inputs 0, .75 and .875. Their two nonzero secant slopes from zero are 1.2973 and 1.5475. Repeated use of the source-dependent aperture here is essential. This obstruction does not cover independent propagation through a source-dependent field.

The onset control is decisive for scope. A first-round detection is possible throughout. Changing the waiting statistic changes the apparent delay on the very same trials. Physical optical time needs an independent link between travel and these records.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyflight
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight.flight
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/FirstDelivery.lean")
```
