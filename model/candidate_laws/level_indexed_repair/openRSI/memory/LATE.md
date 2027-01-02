# Can an early stop predict a second return despite hidden memory?

**[Physics Commons PC-001823](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/) · 2a and 2b · whole Level 0 opening 5007.** W asks whether a receipt arrives alone. W starts on a lone receipt and checks the same label **44 and 88 receipts later**. A control ends one receipt before the last check. Nine workers' records at the stop force the answer even allowing the remaining workers to send arbitrary permitted payments over the relevant links. A separate comparison of completed trials gives 16 matches in 16 cases.

The probability of each individual return can be one half while the probability of returning at both dates is **zero, one quarter or one half**. The test distinguishes these cases on the naturally evolving copies. It uses no reset or extra measurement at the first return.

[Stopped books](stops.json.gz) · [Acquisition](acquire_return.py) · [Predict without reading the final trials](late_return.py) · [Check completed trials](score_return.py) · [Donor experiment](../../openwave/anchor_test/full_opening/release/late/README.md) · [Two separated readouts](PORTS.md)

## The operational question

Let X and Y indicate the positive label at the first and second lag of an undisturbed trial. Write $p=P(X=1)$, $r=P(Y=1)$ and $J=P(X=Y=1)$. The part of the stationary Markov argument that matters for the lower bound is $J\ge p^2$, since $r\ge J$. [Qian's accepted contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/9476) isolates this comparison on the natural arrival population and explains why an invasive tag leaves errors across histories unidentified.

Here is a sufficient control on a device with its own durable records. Choose the scored or stopped arm independently of the history and conceal the choice until stopping. Use the same preparation and ordinary inputs in both. In the stopped arm retrieve the earlier X from the sealed record. Use a later record V available **before** Y and a finite implication for the actual device. Check a validity condition G on V. On G, every continuation allowed by the apparatus has $Y=g(V)$. Histories outside G are retained. With no restriction on their continuation, the sharp information bounds are
$$
 L=P(X=1,G,g(V)=1)\ \le J\le\
 L+P(X=1,\neg G).
$$
Indeed the remainder may return on any share of the uncovered arrivals. The [general criterion](criterion.md) allows finer restrictions. If the implication on G can misclassify at most a probability mass $\epsilon$ of the whole launch population and stopped versus continuing prefix laws differ by at most $\delta$ in total variation, enlarge both ends by $\epsilon+\delta$ and clip to $[0,p]$. Bound p separately with the same population convention. A lower confidence limit $L_*$ including the allowances certifies $\kappa=[p_U^2-L_*]_+$ for an upper limit $p_U$. Require the calibration to meet a declared tolerance before scoring r. Sampling error also matters for physical trials. The [random-arm analysis](PORTS.md#precision-and-failure-modes) gives one conservative procedure.

The implication has to cover unobserved degrees of freedom that can still affect the result. A complete unrestricted black box need not have any such V. A fresh restart, a hidden-history-independent coin and an uninterrupted continuation are three different assumptions. The joint interval needs no fresh coin. Taking G on a sample and simply assuming its answers predict Y would make the procedure circular.

## The preparation and two choices

Use [the reference rule](../../SPEC.md). After initial clearance give one unit to 25, clear, then one to 3 and clear again. Admit 96 each to 0 and 1 together. Count receipts of worker 35, W, from there. An intake is a run of receipts without intervening issues. An issue closes the group. The positive visible label is membership in a singleton intake. W's receipt **1** is the launch, **45** gives X and **89** gives Y. These are equal lags on W's receipt counter. Identifying them as equal durations on an independent physical clock requires a separate calibration.

* The first choice gives three at W immediately after receipt 39 or 40. This is part of the operating program in both scored and control arms. Receipt 45 is single after the first choice and grouped after the second.
* After its own 300th issue from release, donor 0 gets $a\in\{0,1\}$ additional units. At its own corresponding mark, donor 1 gets $b\in\{0,1\}$. Fix b for a comparison and repeat with the other b. No later grant is allowed. Check ordinary and reversed intake priority separately.
* The issue closing the group of receipt 45 precedes the choice at 0. From after the closing issue follow payments $35\to22\to13\to14\to11\to0$ by directed ordinal. On receipt of the last one, 0 has made **186** issues. After the choice a chain in the opposite direction reaches W at 88. The [matched reports](../../openwave/anchor_test/full_opening/release/late/PREDICT.md) include worker 11's prediction from its own book. The payments establish the order. They need not carry X itself.

The archive includes each choice, without a random sampler. Weights below are supplied experimental designs. No command to take part in a test is sent at the midpoint. The donor and W actions define a driven process in all arms. Calling it an isolated free clock would need other evidence.

## A control that ends at 88

Stop a separate native execution immediately after the intake containing receipt 88. This intake is single in the controls. The last entry is the receipt itself. The apparatus stops at the completion of that paying service, before W's next issue. This is a specified service boundary in the executable rule. An apparatus unable to stop there or to align the corresponding prefixes must establish another comparison. It gives no conversion of service order to elapsed time.

Keep the signed books of eleven workers. The two donors let the reader audit the order and admission marks. Hide both their books and the choice labels from the function predicting Y. On each remaining book compute the number of available payments as receipts minus issues since release, adding the known three at W. Each worker had one protected unit at clearance. The last outgoing slot fixes the next slot by advancing cyclically. The **observed pairs** are (available payments, next slot). The two columns are indexed only by the slot ready at 28.

| Worker | Slot 0 at 28 | Slot 1 at 28 |
|---|---|---|
| W | (1,0) | (1,0) |
| 22 | (0,2) | (0,2) |
| 28 | (0,0) | (0,1) |
| 13 | (1,2) | (1,2) |
| 14 | (0,2) | (0,2) |
| 11 | (1,0) | (2,0) |
| 21 | (1,2) | (1,2) |
| 15 | (2,2) | (3,2) |
| 31 | (2,0) | (1,1) |

For the proof it suffices that 11 can pay at least once with slot 0 ready. A worker sends at most three units to successive doors. Each incoming neighbour contributes at most once in a service. Use the [observed door order](../../openwave/anchor_test/full_opening/read.py) and the next turn of W's lane.

1. W and 21 pay 22. Worker 13 pays 14. Worker 28 receives one payment, from 31 in the first column or 15 in the second. Worker 11 pays 14 too.
2. Worker 22 can pay twice and sends to 13 and 21. In the **second column** 28 pays W. Worker 22 cannot join that receipt. W pays at its next opportunity, closing a singleton. Thus $Y=1$.
3. In the **first column** 28 pays 15, so W still waits. Worker 14 received at least two payments. Its first two outgoing doors lead to 11 and 13. Thus 13 receives at least two units from 14 and 22 combined. Its next two outgoing doors are 2 and 22. Worker 15 has received at least one and next pays 28. Both 22 and 28 now have W first. They send together, giving $Y=0$.

The only two incoming neighbours of W are 22 and 28. [The stopped checker](late_return.py) even allows every combination of the omitted incoming contributions relevant to these steps. The proof uses only these nine readings, the wiring, the next service order, the payment rule and no additional funding. The other 29 workers need no Markov assumption. For a physical device any hidden influence on these premises would need its own bound.

## What the control establishes

The stopped books give $X=\mathbf1\{t=39\}$ and predict $Y=a$ on every tested branch, with t the receipt triggering the first grant. Use 39 and 40 equally often. Both individual return frequencies are one half under each of these three weightings.

| Choice at donor 0 | J | Chance of Y on natural first returns | $[p^2-J]_+$ |
|---|---:|---:|---:|
| Independent balanced a | 1/4 | 1/2 | 0 |
| a opposite to X | 0 | 0 | 1/4 |
| a equal to X | 1/2 | 1 | 0 |

The last two can use a paired program chosen at launch. The controls distinguish them even when X and Y have identical individual frequencies. Here the marginal bound $r\ge p^2$ holds in all three, including the arm with no returns through the positive midpoint. Observing that inequality alone would miss the failure of its proposed justification.

For the first program, suppose further that a is a genuinely independent fair choice given every hidden history through X. Then $P(Y=1\mid H)=1/2$ for every such history up to null events. The same observed program weights could instead use a future choice stored in advance. The hidden conditional probabilities can then be zero and one, with identical visible comparisons. The joint result survives. Full independence from every hidden history needs the extra premise.

**Independent reconstruction.** A second reader given the stopped file and preparation before seeing the full replies or the proof predicted the singleton vector and the ordered payers. That reader had seen scheduling discussion. With a equal to one, 28 pays alone. With a equal to zero the payers are 22 then 28 in ordinary priority, 28 then 22 when reversed. The [scoring replay](score_return.py) checks both predictions and the digest of the advance table against the scored intake records.

**Evidence boundary.** The two initial no-addition cases were seen before selecting this comparison. For each priority the other six choice combinations were predicted from the earlier donor experiment before their completion runs. All twelve reserved combinations passed. The nine-worker argument and independent stopped acquisitions followed examination of the completed records. They provide a separate exact certificate. Run **python3 -IBS late_return.py** for the stopped calculation, then **python3 -IBS score_return.py** to compare all 16 completed trials and every retained prefix. With native dependencies, **python3 -IB acquire_return.py** repeats the stopped trials in both traversal orders.
