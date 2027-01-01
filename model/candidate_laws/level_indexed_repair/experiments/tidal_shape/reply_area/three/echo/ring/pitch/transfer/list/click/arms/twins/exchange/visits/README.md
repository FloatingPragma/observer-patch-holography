# One pulse and twelve payments

**2a and 2b · Bounded Level 202, seed 1486.** On each of twelve actual payments, relay 23 checks which neighbours just paid it. Each of two sides registers six times, before and after a single operation. The two sides start in step. After the operation they are always in step for one preparation and always out of step for the other. This predicts a later return period at 40. A separate purchase on a copy also predicts that period.

[When the payment books agree](EARLIER.md) · [Native releases](books.json.gz) · [Purchases](sales.json.gz) · [Reader](check.py) · [Travel comparison](../INTERVENTION.md) · [A different detector](../NINE.md)

[Replay the visits](https://ldc.floatingpragma.ai/?view=openwave&experiment=relay-visits) · [Replay the job test](https://ldc.floatingpragma.ai/?view=openwave&experiment=relay-purchases)

## What 23 does

Use the [ten settings selected by outside observers](../README.md). In one orientation start a single unit at 21 or 38. Sponsor 40 pays relay 23 once each turn of three issues. An intake at 23 groups the incoming payments before its next issues. One side is 38 and the other is 10. Give **five units once to 38** after the first intake at 38 that brings its own receipt count to the chosen threshold or higher. Nothing further is added. Both sponsors still draw on their original funding.

Use every issue by 23 to 10 as a visit. On each visit, read two bits. Did 38 just pay 23? Did 10? Read the intake immediately preceding that group of issues. Repeat on the opposite arm with 10 or 3 occupied, paying 3 once. Here 8 reads the sides 3 and 21 when it pays 21. Sponsor 19 supplies the intake count.

| Window in relay intakes | Visits | Source side yes | Other side yes | Both yes | Both no |
|---|---:|---:|---:|---:|---:|
| 17–40, either source | 12 | 6 | 6 | 6 | 6 |
| 125–148, first source | 12 | 6 | 6 | 0 | 0 |
| 125–148, second source | 12 | 6 | 6 | 6 | 6 |

**No split weights are needed for these frequencies.** Each channel alternates on the visits. Each two successive visits supply one yes and one no. The first ten visits also give identical counts of all consecutive single-channel words of lengths one through three. Each side gives both answers in each release. The 50–50 frequencies come from counting the paid events once each. They do not predict 50–50 odds for the next event.

**What a fuller record reveals.** The first numbered visit in each window is already informative. In the first preparation the source-side bit repeats its earlier value. In the second it flips. The other bit flips in both. An observer who keeps this reference can tell which single was prepared using just one side. A field description must predict this distinction as well as the frequencies. Classical routing suffices here. The [earlier split](../SPLIT.md) answered a different question about distributions **at fixed intake numbers** using supplied weights.

## What the two sponsors see

The pilot used ordinary priority and threshold 48. We fixed the comparison before repeating under reversed priority and at thresholds 61–64 and 81–84. Across 360 releases the first preparation gives a far sponsor return period of **two turns**, the second **four**. Each has the same two trips of seven and eight home turns, including service. The [timing test](../INTERVENTION.md) verifies the contact available for a report after the visit window and before turns 152–159. No new message is inserted.

Repeat at threshold 48 with zero, one, four or six units. All 160 controls use the same instrument. Without the pulse both singles keep the in-step response and period four. With four units both give the out-of-step response and period two, yet their trips differ. With one or six units some releases lose all source-side hits on the chosen visits. Looking only for a change in coincidence counts would miss that failure.

## What a separate buyer can predict

On 160 new releases use thresholds 70, 72, 74 and 76. For each of relay intakes 121–124 use a separate copy after the intake and before service. Hold the other workers. Request a complete turn of three issues from the relay, one at a time. Pay one grant only when refused and retry. Record all three payments and their matching receipts. The purchases never affect the original histories. Count how often the relay could complete the first one, two or all three issues without help.

| Source | One issue | Two issues | All three | Total extra grants | Far period | Home trips |
|---|---:|---:|---:|---:|---:|---|
| First | 4 | 2 | 0 | 6 | 2 | 7, 8 |
| Second | 4 | 1 | 1 | 6 | 4 | 7, 8 |

The two-issue test was chosen after the initial releases. The prediction was fixed before these further trials. Calibrate one unassisted two-issue job to one cycle per four far turns. Two such jobs predict two cycles per four turns. All 160 sets of purchases and later periods agree. Read the far turns 141–156 and start the home trips on 141–144. Travel is predicted separately by the service and clock comparison.

**Why the choice of job matters.** Suppose the four intakes have additive rewards, each a nonnegative nondecreasing function $f(n)$ of the number of issues affordable immediately. The first preparation supports 1,1,2,2 issues in sorted order and the second 1,1,1,3. For the first total to be twice the second requires

$$
2f(1)+2f(2)=2(3f(1)+f(3)),\qquad f(2)=f(3)+2f(1).
$$

Monotonicity forces $f(1)=0$ and $f(2)=f(3)$. Up to positive scale the two-issue threshold is the only nonzero reward of this kind. The frequency ratio is a premise of this characterization. The measured job tests its transfer. No frequency law has been derived for arbitrary preparations.

**Where the calibration fails.** The earlier 3,240 unselected releases give 976 exceptions to the job rule. With 21 occupied and 40 starting, ordinary priority, openings `00020101` and `00021011` give the very same ordered capacities 1,1,3,1 at 23 on intakes 125–128. Yet 40 sees periods four and two. Even preserving the order of capacities misses a distinction that the [outgoing door](../WAVE.md) captures. The work comparison measures a service capacity on a particular funded apparatus. It does not establish a stored energy, a proper time unit or an electron.

## Reproduce

Use `python3 -IBS check.py` here. For fresh releases and matched service traversals use `python3 -IB acquire.py` and `python3 -IB meter.py`. The [acquisition](acquire.py) counts actual receipts for the one grant. The [meter](meter.py) checks the intake before branching and stores the accepted issues and the grants needed to finish them.
