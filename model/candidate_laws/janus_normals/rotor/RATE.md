# Can every home see the same turn?

**Janus Normals · nearest orientation · 2a and 2b.** Yes. On 20 homes and again on 80, every home resolves both components of the last turn. Two readings of the same records give incompatible modular intervals. The [next test](RING.md) keeps the signs as reported. The final law remains open.

[Plan](RATE_PLAN.md) · [Unchanged service](nearest.py) · [Reader](rate.py) · [Records](rate.jsonl) · [Checks](test_rate.py)

## 2a · What changes on a single page?

Let $p,r$ be the first two signed directions, $Q$ the last question and $w$ its verdict. Use the [return contacts](RELAY.md) identified from the seals. At a local home put $P=u=p$. On a return let $v$ be the incoming first direction. Choose $P$ on the line of $p$ toward $v$, and $u$ on the line of $v$ toward $Q$. A home can recover these from the pages it shares. The last question on a return has already arrived when the home answers the middle one.

Set $d=1/\sqrt5$. For the installed probes the [ordinary detector](../RESULTS.md) and [sign table](README.md#integer-check) give, with $c=\cos(\pi/5)$ and $s=\sin(\pi/5)$,

$$
\Pr(r\mid P,u,Q)=\frac{1+u\cdot r}{12},\qquad
\mathbb E[w\mid P,u,Q,r]=Q\cdot F_Pr,\qquad
F_Pr=c r+s(r\times P)+(1-c)(r\cdot P)P .
$$

Indeed the middle line is uniform on the six lines and independent of these inputs. The booked last line is fresh. A relay or an early request can change the orientation of a line. The middle verdict times its question has the same distribution in either orientation. On a relay the orientation of $Q$ can use another home's middle line. The sender and receiver are distinct. These facts follow from [which home uses each draw](relay_kernel.py) and the [middle comparison](request_kernel.py).

Averaging over the twelve directions gives $\mathbb E[r\mid P,u,Q]=u/3$. The reference therefore moves on an oblique input. A stationary raw reference would predict $Q\cdot u/3$ for the last mean. The actual prediction is $Q\cdot F_Pu/3$. The table below tests the difference.

### Two ways to read a sign

Use $g=\operatorname{sign}(P\cdot r)$, $D=gr$ and $W=gw$. The line of $r$ alone determines $D$ once $P$ is known. The five oblique ends sum to $\sqrt5 P$ and the sixth is $P$. Thus the conditional mean of $D$ is $\rho_+P$ for $\rho_+=(1+\sqrt5)/6$. The last mean at fixed $D$ is $Q\cdot F_PD$. The turn preserves the reference. The prediction still needs a measured $w$.

There is an exact ambiguity. Reverse both signs on the parallel line alone. The mean is now $\rho_-P$, where $\rho_-=(\sqrt5-1)/6$. Both codes recover precisely the same original page with their recorded signs. Both keep every trial. Requiring that the parallel line read $P$ selects the first code. This is a convention.

Here is the complete list for deterministic signs $\eta(P,r)$ independent of $u,Q$, applied to both answers. Require the coded mean to be independent of all twelve calibration inputs $u$. Its linear coefficient at fixed $P$ is

$$
\frac1{12}\sum_{\text{lines }n}(\eta(P,n)+\eta(P,-n))nn^\mathsf T.
$$

The inputs span three dimensions and include antipodes. The coefficient must vanish. The Gram matrix of the six dyads has diagonal 1 and every other entry $1/5$, so the signs must be odd on each line. Conversely this suffices. Rotations around $P$ cycle the five oblique lines. Covariance leaves two choices there and two on the parallel line. Just two give a positive mean along $P$. The tests enumerate all 4096 sign assignments at a fixed axis.

### Which modular interval?

For a chosen effective qubit use $\sigma_\rho=(I+\rho P\cdot\boldsymbol\sigma)/2$. With the convention $\sigma_\rho^{it}X\sigma_\rho^{-it}$ the rotation angle in the stated sense is $tL_\rho$, where $L_\rho=\log((1+\rho)/(1-\rho))$. The smallest positive intervals for one turn are **0.520794** and **1.503138**. Even allowing whole turns, no single positive interval works for both. Otherwise positive integer powers of the two eigenvalue ratios would agree. Their norms in $\mathbb Q(\sqrt5)$ are $11/5$ and $5/11$, which makes that impossible.

This reference averages over the sign and middle line. For example, on the first code,

$$
\mathbb E[D\mid P,u,Q,g=+1]=\frac{\rho_+P+u/3}{1+\rho_+ P\cdot u}.
$$

It tilts at oblique inputs. The claimed modular action concerns the specified qubit. It does not extend by this argument to all the recorded tags, the commuting journals or an observer's ball.

## 2b · All 100 homes

The [plan](RATE_PLAN.md) fixes the scores and uncertainty. On oblique pairs the two turn scores reduce to the same raw expressions because $g^2=1$. The last **line** is independent of the middle line and $P$. Its second moment is $I/3$. This proves the two predicted means by averaging the conditional verdict. In particular a fixed direction gives zero sine. The ranges below are the smallest and largest point estimates over homes. The next columns intersect the simultaneous intervals for a common value.

| Homes | Reading | Estimates | Intersection | Predicted |
| ---: | --- | ---: | ---: | ---: |
| 20 | Reference | 0.5333 to 0.5474 | 0.5285 to 0.5521 | 0.53934 |
| 80 | Reference | 0.5351 to 0.5444 | 0.5311 to 0.5485 | 0.53934 |
| 20 | Cosine | 0.7537 to 0.8907 | 0.6409 to 1.0043 | 0.80902 |
| 80 | Cosine | 0.7521 to 0.8663 | 0.6895 to 0.9281 | 0.80902 |
| 20 | Sine | 0.5483 to 0.6473 | 0.3990 to 0.7982 | 0.58779 |
| 80 | Sine | 0.5127 to 0.6555 | 0.4789 to 0.6895 | 0.58779 |

For each group the first two means are $W\operatorname{sign}(P\cdot Q)$ on oblique and aligned questions. Their predictions are 0.24120 and 0.53934. The last two columns test the raw prediction against a stationary raw mean with the signed contrast in the plan. On local inputs the contrast is identically zero by construction.

| Homes | Group | Oblique | Aligned | Raw contrast and half-width | Predicted |
| ---: | --- | ---: | ---: | ---: | ---: |
| 20 | 9 local | 0.2440 | 0.5436 | 0 | 0 |
| 20 | 8 direct | 0.2520 | 0.5484 | 0.0721 ± 0.0241 | 0.0740 |
| 20 | 1 relay | 0.2528 | 0.5470 | 0.0858 ± 0.0680 | 0.0720 |
| 80 | 20 local | 0.2419 | 0.5358 | 0 | 0 |
| 80 | 40 direct | 0.2394 | 0.5409 | 0.0754 ± 0.0076 | 0.0742 |
| 80 | 12 relays | 0.2394 | 0.5494 | 0.0748 ± 0.0139 | 0.0739 |

All 318 intervals contain their predictions. Each of the four return contrasts excludes zero. The simultaneous 95 percent bound assumes independent fresh draws, including across openings. Within each pooled group condition on first inputs and terminal questions. Direct requests use first pages and fresh last lines. For relays only disjoint triples enter the group, so no selected destination supplies a middle line used to set another selected request. The middle lines and answer probes remain independent within a group. The union bound needs no independence between groups or scores. Seeded replay checks implementation agreement. It cannot certify independence of a generator.

### Can a counter time the pulses?

Take the first exchange from 8 to 0 and the third from 0 to 8. The [trace check](test_rate.py) verifies two consecutive sends followed immediately by the reverse verdict in both directions. Consider a clock that adds $\alpha_A$ on sending and $\beta_A$ on receiving at home $A$, in common units. Assume fixed directional delays over these pulses. The spacing of the double send from $A$ to $B$ gives $\alpha_A=\beta_B$. The reverse pair gives $\alpha_B=\beta_A$. Between sending the second pulse and receiving the verdict, $A$ advances by $\beta_A$ while $B$ uses $\alpha_B$ to reply. The implied sum of the two propagation delays is zero. This rules out positive round trips under those counting and delay assumptions. Variable processing costs or an independent clock can change the conclusion. Pulse adjacency is a property of the execution. The journals supply no duration for it.

## Replay

The [pinned Collider](../RESULTS.md#replay) and separate Python settlement matched every opening, including journal digests. Both collectors, 0 and the last home, agreed. On each size the first twelve collections also recover the frozen groups from the seals. The [records](rate.jsonl) give the first seed, count, full digest, per-home alignment counts and four integer sums for the two turn components. The remaining fields hold the paired sign counts and the raw counts by projection coefficients and verdict.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.rate" "$KERNEL" | diff "$d/rate.jsonl" -
python -B -m "$m.rate"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d/test_rate.py"
~~~
