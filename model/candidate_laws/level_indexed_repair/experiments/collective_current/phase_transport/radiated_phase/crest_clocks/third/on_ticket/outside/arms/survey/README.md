# Which clock readings survive a change of inlet order?

**359 receivers each recovered two irregular source rhythms from their own receipts.** All six orders of the three inlets gave the same decoded intervals. The raw counts could differ by two marks. The decisive comparison matches each ordinary payment across settings and checks which mark it can share.

This is level-indexed repair v0.1 on the bounded Level 202 [pilot and guide](../ACTIVE.md). The final law remains open. The guide, drive budgets, receipt priorities and local triggers are supplied apparatus. The experiment measures agreement in clock counts. A conversion to proper time remains open.

## 2a · What the receiver can read

At 63201 keep selected payments on the guide. On a relay's own book B is the preceding station and A the following one. A report arrives from B and buys a turn with two additional grants. The relay pays all three neighbours. It hears back from A. The third neighbour K pays one mark per turn from an independent budget. Collect the instrument payments. Identify the three channels from the ordinary contacts and the local priority chart.

Count M marks from the receipt from A at the relay to the next receipt from B, excluding the two endpoints. Write [A < K] for one if A's payment has priority over K's at the relay, zero otherwise. The [registered prediction](PRIORITY.md) for a spacing of d reports at 63201 was

    M = 2d − 1 + [A < K] − [B < K].

Invert this relation on each receiver separately. As a second check, two successive B receipts enclose exactly 2d marks. The reader matches the decoded gaps to the number of receipts from 63112 between successive answers from 63206 on 63201's own book.

| First to last selection | Recovered spacings at each receiver |
| --- | --- |
| 3 through 41, first word | 1, 3, 2, 7, 4, 1, 5, 6, 2, 7 |
| 3 through 41, second word | 7, 2, 6, 5, 1, 4, 7, 2, 3, 1 |

The two words have identical endpoints and totals. At 1282, the first spacing of one produces raw counts 0, 1 or 2 depending on priority. Every gap d at every home produced 2d − 2 once, 2d − 1 four times and 2d once. These are 43,080 comparisons on two controlled words. The six repetitions and the 359 receivers share a circuit. They do not constitute independent random samples.

## 2b · Locating an event without a clock rate

After b marks, a receipt lies in the bin from mark b through mark b + 1 if the assigned dates respect local order weakly. Compare the same ordinary receipt under all six priority settings. Across settings the largest b equals the smallest b + 1 in every case. The common bin intersection is a single mark. The local rule finds that very mark by counting the marks already received and adding one when the ordinary payer ranks before K. The check covers both endpoints at each of the eleven reports, at each receiver and on both words.

This identifies a mark **if the ordinary receipt and the matching clock marks keep their dates across settings**. Strictly increasing dates for every entry cannot have that property. With ties permitted, the receipt from B and the following answer from A are one mark apart in this comparison. With no cross-setting dating assumption the measured result is the invariant decoded count. The comparison supplies neither a uniform physical period nor a universal origin. A reset of the controller, a change in flight price or a change of apparatus can change the assignment.

The [reader](rhythm.py) takes one book and three inlet ranks. It checks all payment pairs separately after translating the inlet labels. Removing the 371 drives restores every unclocked contact on the two words. One shifted mark preserves the local totals and breaks the return check. The wrong payer chart and a dropped mark also fail. All 14 preparations settled on both collars with opposite service enumeration. [Records](rhythm.json.gz) · [Native experiment](drive.py)

## What failed before this test

The [seven original drivers](PLAN.md) were the recurring receivers with at least two distinct ordinary payers and no outgoing payments. Four had one turn in each gap between receipts. On 62795 and 62797 the counts were zero and two. On 63152 they were zero, zero and two. Equal receipt spacing at those three stations is incompatible with strictly ordered entries and a uniform drive period equal to half a recurring block. With two turns inside a gap the same door pays twice a full period apart. All 15 returns to the original payers repeated their positions every two marks on both the dense and irregular reply runs.

On those books a [clock using the direction of the outgoing turn](TRANSFER.md) fit. It failed on the 364 further drivers, at the same 359 enrolled receivers used above.

| Pair in outgoing door cycle | Zero inner marks | One | Two |
| --- | ---: | ---: | ---: |
| Forward | 60 | 79 | 39 |
| Reverse | 19 | 142 | 20 |

The inner gap runs from A to B with no ordinary issue. A gap shorter than one period excludes two marks. A gap longer than one excludes zero. The registered prices of 14 and 18 in a 16-unit period give 80 discriminating successes, 58 failures and 221 ties. Even grouping by the two exact positions of the payers in the outgoing triplet cannot fix the problem. Each of the six position pairs has examples with zero and with two. The inlet rule was found **after** this comparison. The unequal words above test it on fresh releases. [Original records](books.json.gz) · [All drives](all.json.gz) · [Transfer reader](transfer.py)

## Replay

Run `python -IBS transfer.py`, `python -IBS fit.py` and `python -IBS rhythm.py`. The [dating proof](FIT.md) concerns fixed inlet order on the original recurring circuit. The [free return test](../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/return_clock/README.md) uses a separate apparatus.

In the native environment run `python -IB acquire.py`, `python -IB acquire.py --all` and `python -IB drive.py`. The first two runs include a no-guide control. The wider collar uses reversed enumeration. The two doors from 56724 and 56828 to the drain at 56819 have signed issues only. The reader keeps those issues separate from bilateral transfers.

| Archive | SHA-256 |
| --- | --- |
| Seven clocks | `8f2b205012e1f349c764abdfe47bac58d8610b4947c89683e9481f7f258a9ef7` |
| All clocks | `1859b7771dfabe7001f4600c2c8781371d693462da1e91a9bb16efe42a241bb8` |
| Irregular words | `dc3dea64fb93cc013a1f4fca8bd27c74e7054460a15f7f742f74026f87f288a7` |
