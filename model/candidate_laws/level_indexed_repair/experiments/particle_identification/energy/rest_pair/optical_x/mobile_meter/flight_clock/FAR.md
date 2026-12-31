# A distant clock reads six travel delays and a blank

**On one release U can tell how much later the optical deposit reached T.** U (33360900) counts payments from its own clock source D (33360925). The first reply from T (33360903) carries a record of which two reports T learned first. Two short flights have identical clock counts and identical local payment words at U. That one record separates them. For the longest flight U has to wait for a second reply.

This is a prepared bounded Level 202 measurement under level-indexed repair v0.1. The final law remains open. The six delays are differences from the shortest path on the [B calibration](README.md#2b--from-bs-clock-to-the-arrival-order-at-t) **if** the specified payment delays repeat. Without that assumption U distinguishes six route classes and a blank. There is no common start date for D and X in the reading.

[Two readers without marks](JOINT.md) recover all six classes and vacancy by comparing one bit at the first shared payment.

## 2a · What U can say on its own

Begin with the [catch from 1940](SWITCH.md) in either optical direction. Use its two trigger payments at X. End the unused comparison arm at 32676871. On the guide, one switch gives 10, 12 or 16 payments from X to T. Two independent return trips, from 32670721 through 32676864 and from Y through 32674305, add two payments each. Use all twelve combinations. Ordinary service runs to settlement.

U starts empty facing D. D has 27 extra grants on the first experiment and 30 on the [new test](SECOND_PLAN.md). Mark T with A, the guide at 32670739 with B and the outer clock station 33360919 with C. These are supplied source marks. The two inputs to the reader are U's own word through the first T reply and the original pair pages U has then. Only in the last two rows does it ask whether the second T reply carries B.

| D payments through first reply | Marks in reply | Original at U | B in second reply if needed | Extra returns |
|---:|---|---|---|---:|
| 8 | ABC | AB from T | | 0 |
| 8 | ABC | AC from T | | 1 |
| 9 | ABC | AC from T | | 2 |
| 10 | ABC | AC from T | | 3 |
| 11 | ABC | AC from T | | 4 |
| 11 | AC | AC made by U | Yes | 5 |
| 11 | AC | AC made by U | No | Vacant X |

The [first test](PAGE_PLAN.md) gave the first five distinctions and exposed the last tie. The second reply separated that tie on inspection. We then fixed the whole reader before the 30-grant runs. Both optical directions give the table for all twelve paths and their blanks. A grant supplied locally after removing X reproduces every word and both page records. Thus U recognizes a travel history. The detector cannot identify where the travelling grant was made.

## 2b · Why three marks matter

C reaches U on D's seventh payment. U sends C to T. On the shortest flight T gets B before C and seals AB on its second new receipt. With one extra return, C and B arrive together and T reads C first, sealing AC. T's first reply carries all three marks in either case. U already holds C. Its new union goes directly to three, so U copies T's original page. No conversion of T's credit number into U's time is needed.

* **Remove C.** U now seals its own AB page on receiving AB. The two short paths give exactly the same payment prefix and pages at U.
* **Reverse only T's incoming priority.** B now precedes C in the joint intake. Both original short-path settings give AB at U. Even U's payment words through settlement coincide. T can still distinguish whether it paid K (33360898) between the two receipts.
* **Remove X.** U's own clock still supplies T with enough grants to reply. In particular the entire first reading at U on the 20-payment path agrees with vacancy.

**A bound on the number of labels.** Compare the 10- and 12-payment paths with neither side trip. Start with empty pages. Put the same labels on the same stations in both openings, outside the four sites unique to the two branches. For each receipt through the alarm, trace the issue backwards through all earlier receipts. The set of possible contributors is identical at every earlier receipt at U. At the alarm the differences are exactly 32670725 versus 32670751, 32670744 and 32670723. Hence every received mask agrees. With at most two labels, a station receiving its missing label seals its own pair before copying. A page for the pair cannot arrive before the full pair of labels. Thus U's masks, payment prefix and retained pair pages agree for any such placement. This proves a three-label minimum for this comparison and these readings. A tag on a branch unique to one route can instead reveal which way the payment went.

## Why the first clock missed

The [first forecast](FAR_PLAN.md) was 6, 7, 9, 6 on four switch positions. We measured **7, 8, 9, 7**. The late alarm arrived before the guide, exactly as with X absent. With a resident at U we forecast 6, 7, 8, 6 and measured **7, 8, 8, 7**. The opening did not establish the assumed relative start. The clock also feeds the instrument it times.

T starts empty. It keeps the first unit, pays K with the second and U with the third. Before the alarm its inputs on these trials come from U and the guide. U pays T every third D receipt. Changing U's first door changes when T can reply. In D counts the second and third clock inputs bound the alarm. A guide before the second has to wait. After the third it cannot have caused that reply.

| First door at empty U | T's second and third clock inputs | 10 | 12 | 14 | 16 | 18 | Blank |
|---|---|---:|---:|---:|---:|---:|---:|
| T | 6 to 9 | 7 | 8 | 9 | 9 | 9 | 9 |
| V | 7 to 10 | 7 | 8 | 9 | 10 | 10 | 10 |
| D | 8 to 11 | 8 | 8 | 9 | 10 | 11 | 11 |

The [three-door comparison](PHASE_PLAN.md) predicted these changes, including the [intermediate and blind paths](LIMIT_PLAN.md). The median over three copies restores the first four values. The marked reader above needs one copy.

## What turns the route reading into a delay?

Withhold D, T and U. Start at X's receipt from 32676876. Follow only the unmarked guide's local prefixes through Y's first issue to T. Subtract the shortest guide's passage sum. Elimination against the 18 earlier B purchases gives exactly the last column in B returns on each live path, including the two different placements of a return. This step assumes repeatable delays indexed by payer, station, ordered intake, recipient, issue count and slot. The interval includes handling. Counting intermediate payments also predicts these differences. Neither the absolute duration of a return nor a proper time standard follows. The signed reading at Y on the earlier guides used a separate instrument. The clock supplies no independent electric response, inertia or particle identity.

## 1 · Replay

Run `python -IBS far_read.py` here. The reader matches every issued payload with a received one and reconstructs pair authors and credits from the local books. For native acquisition run `python -IB far.py`, then repeat with `--phases`. Run `python -IB pages.py`, then repeat with `--test`. Each command compares with its stored decompressed archive. Widths nine and ten agree with opposite scans. The initial occupied-U attempt exceeded the five-contact reporting roster. The final roster includes the next ring. The cleared shield stays at five.

[First clock](far.json.gz) · [Three doors](phases.json.gz) · [First replies](pages.json.gz) · [Second test](second.json.gz) · [Digests and reader](far_read.py)
