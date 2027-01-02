# A relative sign at fixed local probabilities

**2a · OW-03/30.** U records two signals. Each comes with a payment from C half the time in either of two prepared lists. In list I, C accompanies both or neither. In list II, C accompanies just one. On separate copies a joint operation distinguishes the lists perfectly. It works before U's second signal. This is a physical measurement of a binary correlation. Two classical bits suffice.

[Plan and selection](SIDES.md) · [Acquisition and reader](sides.py) · [Native records](sides.json.gz) · [When the prediction breaks](README.md)

## What the observers do

Use the first bounded Level 202 placement in ordinary order. U, C, X, H, V, Y and D are 65180, 65183, 65176, 65165, 65166, 65163 and 65178. P is 65157 and S is 65171. U counts P receipts after release. Stop immediately after the intake of the specified P. Continue the free trial. Record a bit at that P and at the next S, one if C pays alongside the signal and zero otherwise.

On separate copies at that stop, hold ordinary service. A letter offers its station one ordinary payment with no extra money. The left test XXC asks whether C pays D on its offer. The right test DD asks whether the second offer pays C. For the joint test DDCXDCD keep **only the last recipient or refusal**. No earlier answer selects an offer. It uses no phase label, price or date.

| Equally weighted within each list | C with P, S on free copy | Left, right on separate copies | Joint last payment | Swap offers 5 and 6 |
|---|---|---|---|---|
| I · 62094, A at P9 | 00 | 10 | C | refused |
| I · 64844, A at P8 | 11 | 01 | Y | refused |
| II · 64844, A at P9 | 01 | 11 | refused | refused |
| II · 64844, neither at P8 | 10 | 00 | refused | refused |

These are exact counts with nine extra grants at the stated site. The laboratory gives each row in a list probability one half. Every entry holds on opening 54, where the four stops were selected after examining the records, and on **71 and 84**, where the table was fixed first. The latter eight cases test transfer. They reproduce the seven local payment conditions, even though V’s earlier record is different on all three openings for each row. All three openings had been selected for an [earlier unperturbed experiment](../../SECOND_PLAN.md).

For example, compare the two A trials at P9. U's and C's respective books up to that point match exactly. Neither can determine from its own past whether C will accompany the next S. The right test distinguishes the trials and the joint payment changes from C to refusal. The stop and copies are supplied. U need not have learned the results of those tests before S arrives.

## How much agreement can be proved?

Divide the apparatus into U X C H and V Y D. On just one side, start a new notebook at the cut. Ask any sequence of its stations to pay. The other side can receive, with no responses sent back. An observer may choose the next offer from replies so far and keep the full new record. The old record, initial ticket numbers and any source labels are excluded.

The following pairs give spendable count and next door, numbered from zero. The [reader](sides.py) recovers both from ordinary receipts and issues. The two rows in each column occur once in **each** list, in different combinations.

| Left condition | U | X | C | H |
|---|---|---|---|---|
| Left test 1 | 1,2 | 3,1 | 0,0 | 0,0 |
| Left test 0 | 2,1 | 2,1 | 0,2 | 0,0 |

| Right condition | V | Y | D |
|---|---|---|---|
| Right test 0 | 1,0 | 0,0 | 1,0 |
| Right test 1 | 1,1 | 0,1 | 2,0 |

Equal counts and doors give identical refusals or identical recipients on any first local offer. On success debit the sender, advance its door and credit the recipient if local. The two local tables still agree. Induction gives **the same distribution of replies to every such isolated test**, including adaptive tests. The conclusion covers the stated instruments only. U’s earlier P8 records, for example, distinguish the two P8 preparations.

## Why the joint test succeeds

C initially has nothing to spend. Let the two isolated bits be $a,b$. In the joint sequence the first two D offers leave C with $b$. Its first offer sends this to D if $a=1$ and to X otherwise. X then pays C in every case. The next D offer spends any returned payment. C's next payment now reaches D precisely when the bits differ. This leaves one final payment in list I and none in list II. Swapping the middle offers lets D use any returned payment before the final test. The control always refuses.

For these rows $a$ is the complement of the first companion bit and $b$ equals the second. D reads equality of the free bits, or the product of their signs when each bit is coded as ±1. The free histories, the two separate operations and the joint operation agree on that relation. A classical correlated preparation gives the exact table including the control. Nothing here establishes a continuous relative quantum phase, Born probabilities, a uniquely quantum detector or an undriven frequency tied to rest energy.

Run `python3 -IBS sides.py` to verify every changed entry, ticket, local condition and comparison. Use `python3 -IB sides.py --renew` in the native environment to reproduce all twelve histories and interventions byte for byte.
