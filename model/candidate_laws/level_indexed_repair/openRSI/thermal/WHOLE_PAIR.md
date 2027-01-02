# Two issues exchange order on a free path

**2b · OW-27 · Whole Level 0 opening 5007.** Observers 17 and 15 each record two receipts with an issue between them. Their entire receipt intervals exchange order across two trials. Both local journals, the carried clock marks and the carried pages agree at the two observers. **One initial grant launches each path. There is no further admission before collection.**

## What the two observers can compare

Use the same [cleared opening](../../openwave/anchor_test/full_opening/README.md) and ordinary priority. Give one unit to 2 on one copy and to 20 on the other. Neither donor is a neighbour of either observer. Match each issue to its receipt by the payer, door and ordinal. Only the recipient can pay next. A passage counts one such transfer, with the first recipient numbered 1. This number locates an event on a causal chain. It carries no unit of time.

| Reader | Local receipts | Entries through clearance on both arms | Passages from 2 | Passages from 20 |
|---|---|---|---|---|
| 17 | 93, 94 | +4, **−26**, +26, −4 | 17, 19 | 39, 41 |
| 15 | 91, 92 | +12, **−10**, +10, −12 | 43, 45 | 19, 25 |

Plus means received from, minus means paid to. The compact words are `fbf9fdfa` and `fcfafbf8`. The [packet archive](../../openwave/charge/coverage/signed_exits/arrival/books.json.gz) also gives the expanded journals. At **each** of these eight entries per arm the packet carries label mask 31 and credits (101, 99) of readers 0 and 11. All ten page slots match between arms at corresponding entries. The check includes the marks in transit even though only the designated readers keep a peer-clock log. It assumes the original reader placement. Other workers' records and the full causal past can differ.

**One distinguishing reading.** Ask 10 who paid on its credit 97. The answer is 1 for the grant at 2 and 15 for the grant at 20. The first path from 15 back to 15 is $15\to10\to15$. The second is $15\to10\to19\to10\to1\to10\to15$. Both returns at 17 follow $17\to26\to17$. As a preparation control, fund 1 instead. Now 15 itself hears 10 first.

## The two clock constraints

Take each observer's own last pre-choice receipt, 92 at 17 and 90 at 15. Let $D_u(g)$ be the elapsed interval from that receipt to the **bold issue** at u after grant g, in a stationary comparison preserving the shared past. The two origins can differ. Subtraction cancels them. From 2 the issue by 17 precedes the issue by 15 by 26 deliveries. From 20 the reverse chain has 20 deliveries. For nonnegative local holds and a certified lower bound d on a delivery in those units,

$$
D_{17}(20)-D_{17}(2)+D_{15}(2)-D_{15}(20)\ge 46d.
$$

Strictly positive deliveries suffice for a strictly positive left side without a numerical bound. Even replacing each issue by an arbitrary date between its receipts leaves at least $(43-19)+(39-25)=38$ deliveries across the two chains. No deterministic rule on these local records alone can repeat both elapsed intervals with unchanged clock conversions.

**What this leaves open.** Equal flights still fit with variable waits. Suppose the gap at 15 and its initial hold repeat, and each directed flight repeats. Then the hold at 10 on the short return must equal **all five** intermediate holds on the long return plus the four extra flight durations. This follows by cancelling the flights $15\to10$ and $10\to15$. For example, with unit flights give the turn $15\to10\to15$ a hold of nine and every other turn a hold of one. Counting also the initial hold before the first dispatch, both gaps at 15 then cost twelve and both gaps at 17 cost four. Their start dates relative to the pre-choice records must still change. No value of d or gravitational delay has been measured.

## Can an active question separate the origins?

On [separate copies](../../openwave/charge/coverage/signed_exits/arrival/active.json.gz), add one unit at the recipient immediately after **one** indicated receipt. The entire subsequent local journal of the challenged observer matches across the two origins on all four tests, ten entries after the first receipt and eight after the second. The wider payment books differ. This excludes just these local questions. The choice of observers and trials was retrospective.

Run **python3 -IBS whole_pair.py** here. The [replay](whole_pair.py) traces the [uninterrupted releases](../../openwave/charge/coverage/signed_exits/arrival/acquire.py), matches the first stage of the [purchase archive](../../openwave/anchor_test/full_opening/books.json.gz) before the later probe at 18, and checks the active replies separately.
