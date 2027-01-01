# Three purchases predict the next frequency

**2a and 2b · Bounded Level 202, seed 1486.** Can 23 and 10 predict the period that 40 will record? They can with three successive bills. Each bill states the number of additional units needed to complete three issues and whether 10 was served before the first additional unit. Neither the opening label nor a reading from 40 enters this prediction once the purchase times are selected.

[Purchases at 59](bills59.json.gz) · [Purchases at 83](bills83.json.gz) · [Native instrument](buy.py) · [Finite check](bills.py) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-bills)

## What the observers do

Use step 27 of the [two new schedules](CADENCE.md). The early clock comparison at 19 and 40 sets the observation window. Each turn of 40 pays 23 once. Match the center turn at 40 to the intake at 23 containing that payment. On a separate copy after that intake and before 23 issues, hold all other workers. Ask 23 for three issues one at a time. On refusal supply one unit and retry. Check all three destinations on the copy. Count 10 as served early if it receives payment before any refusal, including when no refusal occurs.

Repeat on fresh copies at the next three intakes of the original history. Use only the first three purchases for the forecast. The fourth checks other choices of starting position on the repeated pattern. On the original history, 40 records returns in the eight turns beginning eight turns after its center. Both service traversals reproduce every purchase and the untouched original books and reports.

## Equal prices can hide a different period

In a bill $(p,b)$, $p$ is the price and $b$ is one when 10 was served early. These two openings both give period two at 19, returned reports in eight and ten turns, and identical work counts at both relays. The labels are included for checking the [earlier calibration](CADENCE.md).

| Opening extras | Label at step 27 | Three bills at 23 | Fourth bill | Later returns at 40 | Period |
|---|---|---|---|---|---:|
| 38, 23, 23 | (7,7) | (0,1), (2,0), (2,1) | (2,0) | 11001100 | 4 |
| 21, 21, 38, 3 | (0,8) | (2,0), (2,1), (0,1) | (2,0) | 10101010 | 2 |

The price lists alone are rotations of each other. Even retaining all three prices to reach individual outlets, then forgetting the intake order, gives the same four vectors. In door order 40, 10, 38 these are $(0,0,0)$, $(0,1,2)$, $(1,2,0)$ and $(2,0,1)$. To obtain a price to reach a door, count the extra units paid through its first issue on the copy. This rules out any frequency conversion that uses only this unordered list, even with the stated work counts, home period and trips. Ordered service retains information lost in the total bill.

## Why three suffice

The [relay rule](../../twins/exchange/WAVE.md) gives one issue for each incoming payment on these quiet stretches. One payment comes from 40 at each intake. Each side pays once per four intakes. The two side positions and first door therefore give $4\cdot4\cdot3=48$ possible starts. For $n$ incoming payments and next door $h$, the bill is

$$
p=3-n,\qquad b=\mathbf{1}\{(1-h)\bmod 3<n\}.
$$

The first $n$ issues cost nothing extra. Door 1 serves 10. On the original history, a return to 40 occurs when $(-h)\bmod3<n$. Advance the door by $n$ modulo three. Six issues in four intakes restore the door. The reader checks the matching intake pattern and issue lists over sixteen intakes, and checks that 40 receives the predicted returns before the next turn.

Enumerate those 48 starts **before** looking up the measured bills. Each of the 28 different triples predicts just one period. Of 14 two-bill sequences, five permit both periods. Both outcomes of the ambiguity occur on the panel under cyclic shifts. With the original center held fixed, two pairs are ambiguous. Even an entire repeating sequence of prices alone can stay ambiguous. The same holds for the flag alone.

All 320 original releases were tested, including both receipt priorities, with four purchases each. Each pace gives 94 periods of two and 66 of four. The calibration releases helped select the control. The bills test a deduction from the service rule on copies of those releases. They measure the price of a specified service. The experiment does not identify an independently conserved excitation energy or show that price is proportional to frequency.

Run `python3 -IBS bills.py` here. With model dependencies `python3 -IB buy.py` repeats the 1,280 purchases under each traversal.
