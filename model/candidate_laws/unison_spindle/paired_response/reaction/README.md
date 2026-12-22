# Can the observers measure the price of changing a pair?

**They can distinguish a change in the rule.** Allow an opposite pair to disappear and give its two witnesses one opportunity to reverse that choice. Ordinary moves and losses on small spheres then constrain what happens on returns on larger spheres. The unpriced experiment admits zero. We have no measurement of a positive rest energy.

These are modifications of the [work experiment](../WORK.md) with the Unison Spindle and Loom hands. Both native laws still force the loss. Neither has this return. The final law remains open.

[Plan](PLAN.md) · [Local rule](rule.py) · [Collider extension](repair.mjs) · [Receipt check](verify.mjs) · [Measurement](read.py) · [Tests](test_reaction.py) · [Replay](../README.md#replay)

## 1 · Substrate

### Why limit the opportunity to return?

Imagine allowing two singles at **every** meeting to create a vacancy and a double in either orientation. Keep the same first consent, as soon as either all vacancies or all doubles are gone. Consider the [work comparison](../WORK.md#start-from-an-observable-exchange) with an extra cost $D\ge0$ to create a pair. This is a calculation on a proposed alternative.

Let $O$ and $Z$ be the opening mean and half-difference. At two singles the two directions use disjoint signs of $Z$. Given $O$, each has probability $\frac12\exp[-\max(0,1\pm O+6D)/3]$. If either exponent vanishes the sum is at least half. Otherwise the sum is $\exp(-1/3-2D)\cosh(O/3)$. An entering vacancy and double can equalize with probability at most half. Hence **any** two entering loads with sum two have probability at least

$$
\epsilon=\min(1/2,\exp(-1/3-2D))
$$

of leaving an opposite pair. This bound allows an arbitrarily large field.

Count $R$ contacts that come last at **both** homes. They are disjoint. Expose all other appointments of a write first. Let $d$ be the absolute difference between total load and home count. Consent requires exactly $d$ homes with loads different from one. Each last contact whose entering sum differs from two must contribute at least one such home. If more than $d$ do, consent is impossible. Otherwise at least $R-d$ of the last contacts must end as two singles. Their fresh contrasts are independent given the past and their opening means. This uses the ideal independent Gaussian inputs.

For a fixed booking that starts mixed, a union bound over $T$ writes gives

$$
\Pr(\text{consent by }T)\ \le\ \min(1,T(1-\epsilon)^{\max(0,R-d)}).
$$

[Read the appointments](terminal.py) in the [20 quiet work bookings](terminal.json). Receivers 0 and 79 on level 1, or 0 and 319 on level 2, checked the journal at each preparation with both hands. The work manifest SHA-256 is `6bb3748c4c554b21f2b8c9a6ec0c3cafa4d6425e1c65da137f641c3b13d04246`. With $D=0$ and $T=10,000$ the bound is uninformative for all eight level 1 preparations. On level 2, $R-d$ ranges from 25 to 57. Even the weakest of the twelve bounds is below 0.000299. The original work runs settled in 27 to 449 writes on those level 2 bookings. Only the opening loads and priorities carry into the calculation.

The obstruction grows with size. For independent continuous priorities on a simple trivalent graph without triangles, each end chooses its last neighbour uniformly among three. The two sets of three priorities at the ends of an edge are disjoint. Thus $\mathbb E R=n/6$ on $n$ homes. Changing one priority can change the choices of at most three neighbours, hence $R$ by at most three. The bounded differences inequality gives $\Pr(R<n/12)\le e^{-n/648}$. For independent opening loads in $[0,2]$ of mean one the same inequality gives $\Pr(d\ge n/24)\le2e^{-n/1152}$. These bounds concern the counts. An already settled opening requires no write. On a mixed opening outside those tails, any fixed finite price leaves a bound exponential in $n$ for a polynomial write budget.

### One return from the witnesses' last record

On an odd sum offer the swap. On opposite marks offer equalization. Two singles have an offer only if the previous appointment of these very ends recorded a loss. Offer the inverse of that loss. All other cases hold. A missed or refused offer expires. The public word already contains all four loads. No extra memory register is needed. A return restores the local loads. It need not restore the links, hand, field, or any earlier world.

For gain $s$ at the lower end put $h=0,-1,+1$ for swap, loss and return respectively. Use

$$
\operatorname{erfc}(s Z/\sqrt 6)<\exp[-\max(0,1+sO+6hD)/3].
$$

For a fixed offer the [integrated move probability](../WORK.md) becomes $p(u)$ with $u=se+1/2+6hD$ and central field $e$. Reversing $s,h$ at $e+s$ negates $u$, so the two probabilities have ratio $\exp(-u/3)$. This compares available offers. It gives no global detailed balance. An unused offer can expire and the last write can still issue one.

**Settlement.** For a fixed connected sphere under the same independent draws, [the directed cut argument](../WORK.md#why-settlement-survives-large-circulating-fields) still applies. The divergence equals the load change even for returns. Draw a directed edge from each end whose signed field for gaining a unit is at most $2n$. A shortest directed path from a vacancy to a double has only singles inside. Advance the vacancy one edge per write and accept the final loss. Hold every other contact. Each hold has conditional probability at least half since at most one direction is offered. In $n$ writes the signed field on the path grows by less than $3n$. Each required move has probability at least $p(5n+1/2)>0$ for either setting since a loss lowers the cost.

Recompute a path after each loss. Within $n^2$ writes this sequence can remove all minority marks. There are at most $3n^3/2$ appointments, so its probability has a positive lower bound depending only on $n$. Iterating in blocks proves almost sure settlement at fixed size. This proof supplies neither an efficient bound nor termination for every deterministic stream.

## 2a · What the receivers read

Use [the eight preparations](PLAN.md) at each of two settings. In all 32 settlements, both hands gave the same transfer measurements. Count each pair of hands once. The manifest SHA-256 is `39f9b6bb8983353695adbb36643799aca338abe0b2eaf2ac284bc604f004b967`. The comparison pools separate preparations. A single observer has access only to its own settlement.

| Supplied pair price | Writes | Losses / offers | Unused at stop | Changed inputs | Returns / offers |
|---|---:|---:|---:|---:|---:|
| 0 | 651 | 274 / 691 | 10 | 47 | 86 / 217 |
| 1/4 | 588 | 244 / 547 | 8 | 49 | 56 / 187 |

The losses minus returns equal 188 in each arm. The losses also equal unused offers plus changed inputs plus actual opportunities to return. No claim of particle persistence rests on a matched word.

**Predict before seeing the contrast.** Given the offer and opening mean, predict a move with probability half the threshold. Compare the total log probability of the observed choices with three alternatives in order. Drop $O$, reverse its sign or exchange settings. Positive differences favour the stated comparison. These are sequential scores in natural logs. They do not count the two settings as independent trials.

| Price | Choice | Drop mean | Reverse mean | Exchange settings |
|---|---|---:|---:|---:|
| 0 | Loss | 19.47 | 109.08 | 12.25 |
| 0 | Return | 7.53 | 37.41 | 10.62 |
| 1/4 | Loss | 11.45 | 29.63 | 13.40 |
| 1/4 | Return | 9.25 | 37.08 | 3.13 |

**Read the offset.** Reveal $Z$. When $sZ>0$ the move occurs exactly when

$$
hD<[-3\log\operatorname{erfc}(sZ/\sqrt 6)-1-sO]/6 .
$$

Intersect the half-lines, allowing signed prices for this diagnostic. Refusals include equality. The table gives outward rounded enclosures of compatible values under the comparator, with no sampling interpretation.

| Price | From losses | From returns | Together |
|---|---|---|---|
| 0 | [−0.009083, 0.000042] | [−0.020581, 0.002373] | [−0.009083, 0.000042] |
| 1/4 | [0.246696, 0.252568] | [0.225519, 0.254843] | [0.246696, 0.252568] |

At level 1 seed 323001 both settings gave identical active records with each hand. That booking cannot distinguish the settings.

**Independent field check.** Select the signed transfers $g_t$ for the given choice, setting the first write to zero. Read the closes $C$ and [loop reports](../../../unison_loom/BALANCE.md) $z$. Sum $g_t^T(C_t-C_{t-1}+Bz_t)$ and divide by $\sum_t\|g_t\|^2$. The exact field would give gain one. The closing and loop meter errors do not enter future moves. Conditional on the path, the numerator variance is $3\sum_t\|g_t-g_{t+1}\|^2+(39/25)\sum_t\|B^Tg_t\|^2$, extending $g$ by zero. The first term accounts for shared closes.

| Price | Choice | Transfers | Gain | Individual 99.9% normal interval |
|---|---|---:|---:|---|
| 0 | Loss | 251 | 1.024 | [0.501, 1.548] |
| 0 | Return | 86 | 1.180 | [0.285, 2.075] |
| 1/4 | Loss | 216 | 1.227 | [0.662, 1.792] |
| 1/4 | Return | 56 | 1.095 | [−0.014, 2.204] |

All four intervals include one. The last also includes zero.

## 2b · Predicting returns with the numerical settings hidden

Take the paired opening reports as given. Can we infer how a loss affects a return without knowing the slope or offset of the comparison? Use only positive signed contrasts for this question. The others always refuse. Let $r=-\log\operatorname{erfc}(sZ/\sqrt 6)$ and $o=sO$. Assume a positive linear comparison

$$
u r-o>t_j
$$

for a move of type $j$. Allow unknown $u>0$ and thresholds for ordinary moves and losses. The [calibration](calibrate.py) reads neither the numerical price nor any return outcomes. It uses four complete level 1 preparations for each instrument. The two instruments have separate calibrations. Their labels tell us which calibration applies. The execution audit separately checks the actual settings.

Within each type compare every move $m$ to every hold $a$. A threshold exists precisely when $u(r_m-r_a)>o_m-o_a$ for all such pairs. These constraints bound $u$. At each allowed $u$, the largest hold gives the lower threshold limit and the smallest move gives the upper limit. Both limits increase with $u$ since $r>0$. Use their outer endpoints. This enlarges the range by allowing different parameters to attain different extremes. For ordinary threshold $t_0$ and loss threshold $t_-$, compare three predictions for $t_+$.

* Opposite change gives $2t_0-t_-$.
* Ignoring the price gives $t_0$.
* Repeating the loss change gives $t_-$.

A forecast requires every point in the enclosing box to agree, with a numerical margin of $10^{-9}$. The 1,745 and 2,086 eligible training decisions constrain $u$ to [2.9969, 3.0136] and [2.9864, 3.0129]. They constrain $t_0-t_-$ to [−0.1541, 0.0048] and [1.0370, 1.6209]. These differences concern reported thresholds. Dividing by six to read a price uses the kinetic convention.

On the first level 2 preparations the opposite change got 81 of 82 and 69 of 74 decisions right, leaving the rest undecided. The aggregate outcomes were already known when we designed that analysis. We then froze the reader and [repeated the comparison](transfer.py) on four fresh level 2 preparations with both settings and both hands. The manifest SHA-256 is `6698c0e9df153bc5a342d8b92d7d0ac28b45fdb805241b9ada2fdde16d823cb4`. Each row gives the counts of correct, wrong and undecided decisions in that order. This test conditions on the current reports. It differs from forecasting before the contrast above.

| Instrument | Favorable returns | Opposite | Ignore | Repeat loss |
|---|---:|---|---|---|
| Unpriced | 117 | 115 / 0 / 2 | 117 / 0 / 0 | 116 / 0 / 1 |
| Injected 1/4 | 93 | 88 / 0 / 5 | 76 / 17 / 0 | 57 / 31 / 5 |

All three alternatives survive in the unpriced arm. Only the opposite change survives in the injected arm. The transfers match across hands. Each [Spindle](../spindle.jsonl) and [Loom](../../../unison_loom/paired_transport/loom.jsonl) receipt names the receivers, the booking and both seals. Replaying a different appointment order within the same local priorities checks the schedule. The full Python law uses the Collider scheduler with the changed local transition and the Collider delivery services. The contrast rank uses the same Gaussian model in the rule and the inference.

**What remains indistinguishable?** If the apparatus adds offsets $a_h$, the threshold depends on $6hD+a_h$. Replacing $D$ by $D+c$ and $a_h$ by $a_h-6hc$ preserves every decision, hence the whole history with fixed draws. The closing meters measure the transferred unit in either account. To distinguish them, an observer needs an independent reading of energy exchanged with the apparatus, or a separately calibrated response of the same stable preparation during propagation. The threshold alone supplies neither a particle identity nor a proper clock. It cannot provide the inverse electric coupling for the cell area equation.
