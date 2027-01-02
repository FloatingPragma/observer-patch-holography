# Where would observer 11 mark half a turn?

**2a and 2b · OW-03, OW-26/27 and OW-30.** Observer 11 starts a timer at its 151st issue and stops at its 166th. The shortest pair of repeating issue clocks specified below puts the halfway point strictly **after issue 157 and before 158**. A longer pair fits the same signed payments and puts it **after 160 and before 161**. One independent timing measurement could distinguish the predictions. No such timer reading is in the archive.

[42 primary releases](../frequency/README.md) · [Signed books](../frequency/records.json.gz) · [Replay](phases.py) · [Payment paths](README.md)

## A test inside the repeating stretch

Use complete Level 0 opening 1744, stock four, placement 1. Prepare the blank, A at 34, B at 37, AB, BA, AA or BB by separate grants and clearances. Load 1, then 0 on the intake reaching its second receipt. Use 240 each or raise either to 402. Keep the two priorities separate. Count issues from release regardless of payee.

On AB read four direct payments. A cross-station inequality follows the issue to its receipt and then to the receiver's next issue. A number in parentheses is a local issue number.

$$
18(121)\lt11(153)\lt11(156)\lt18(123),\qquad
11(162)\lt18(128)\lt18(130)\lt11(164).
$$

Three gaps at 11 are strictly inside two at 18. Later, two at 18 are strictly inside two at 11. A constant price per issue at each station and an affine conversion would require their price ratio, 11 divided by 18 in the same units, to be both below 2/3 and above 1. The relative mean gap price has to grow by a factor greater than 3/2 between these comparisons. No starts need to coincide.

Each of the 42 records separately excludes constant prices, both for counting issues and for counting receipts. For each direct payment take the last tick through issue at its sender and the first tick at or after arrival at its receiver. Use ticks 151 through 210 at 11 and 121 through 168 at 18. If $X_i\lt Y_j$ and $Y_l\lt X_k$ in these tick numbers, then $(k-i)p_{11}\gt(l-j)p_{18}$ under constant prices. Keep positive interval lengths or reverse both differences for upper bounds. For issues 30 records give a strict lower bound of 1 and upper bound of 2/3. The other 12 give 2 and 1/2. For receipts the closest case gives strictly above and strictly below 4/5.

This transfers the [outgoing payment test](../../../../../../openRSI/thermal/shells/OUTGOING.md) to two different observers. The result allows stationary prices for whole turns. A complete repeating exchange can use the same ordered phases with a common period each time. Counting 15 issues at 11 against 12 at 18 in each turn misses both short comparisons.

## Which repeated gaps would work?

Let $X_i$ be the date of issue $150+i$ at 11 and $Y_j$ the date of issue $120+j$ at 18 in a common comparison. Keep strictly increasing dates. Here are the extra hypotheses.

* Fifteen gaps at 11 and twelve at 18 span the same duration from any phase. Normalize it to 60 in each release.
* The two gap lists repeat with lengths $p$ dividing 15 and $q$ dividing 12. Keep the normalized lists fixed across releases with the indexing above. Origins are free on each record. Count slots in both lists, including any redundant slots.
* Respect local posting order and each matched payment. No bound on transit or handling time is imposed.

The **unique pair minimizing $p+q$ is (5,3)**. This identifies two lengths in this family. The records give no reason on their own to minimize the number of slots.

Each exclusion uses direct payments checked in two interior turns. Indices may be translated together by 15 and 12. Differences taken across preparations always compare durations in units of a turn.

* **(3,6).** On blank, $Y_1\lt X_3\lt X_6\lt Y_3$. On BB, $X_{11}\lt Y_7\lt Y_9\lt X_{14}$. Both X spans are 12. The two Y spans are identical by the six-gap rule but must be greater than 12 and less than 12 respectively.
* **(3,4).** On blank, $X_{12}\lt Y_8\lt Y_{10}\lt X_{13}$. On BB, $X_4\lt X_5\lt Y_2\lt Y_{12}\lt X_{18}$. The two Y spans add to 60 because the gaps starting at 8 and 9 match those at 12 and 13. The enclosing X spans from 12 to 13 and 4 to 18 also add to 60 because the gap starting at 12 matches that at 3. Strict containment is impossible.
* **(5,2).** On blank, $Y_4\lt X_7\lt X_{12}\lt Y_8$. Each span would be 20.

Every allowed pair with sum at most eight except (5,3) divides one of those three pairs component by component.

## A local prediction from the shortest lists

For (5,3), set $X_1=0$. Five gaps at 11 span 20 and three at 18 span 15.

* On blank, $20=X_6\lt Y_3\lt Y_4=Y_1+15$. Thus $Y_1\gt5$. Also $Y_{10}=Y_1+45\lt X_{13}=X_3+40$, so $X_3\gt10$.
* On BB, $X_2\lt Y_{-1}=Y_2-15$ and $Y_3+15=Y_6\lt X_{11}=40$. Hence $X_2\lt10$. Read the first comparison a turn later inside the window.

The X gaps are shared, so every release has $X_2\lt10\lt X_3$ and $X_7\lt30\lt X_8$. That gives the stated test at 11. At 18 the first gap exceeds 5, since on blank $X_{12}=X_2+40\lt Y_8=Y_2+30$ and $Y_4=Y_1+15\lt X_7=X_2+20$. The second gap is below 5 by $X_2\lt Y_2-15$ and $Y_3\lt X_7=X_2+20$ on BB. Thus 18 should pass the midpoint of issues 121 to 123 **before** issuing 122. On AB the two [pulse dates](../frequency/README.md) after issues 121 and 127 are separated by half a turn on this clock. Turning the pulses themselves into the timer would assume the result.

These tests require a stable independent timer. With a calibrated [two-level transition](../../../../../../openRSI/thermal/shells/TURN_SCAN.md), for example, measure squared angles for intervals from 151 to 157, 158 and 166. The first two should straddle one quarter of the third in that order. Require simultaneous error bounds that separate the readings. No uniform positive margin is claimed.

## Two fits and a control

Write down the first dates, then repeat by adding the indicated duration. All dates use local issue ordinals.

| Fit | First X dates | Repeat X after | First Y dates before offset | Repeat Y after | Y offset on BB, otherwise |
|---|---|---:|---|---:|---|
| Shortest | 0, 5, 14, 15, 16 | 20 | 0, 10, 13 | 15 | 11, 8 |
| Longer | 0, 1, 7, 8, 9, 10, 19, 20, 21, 22, 31, 32, 42, 43, 44 | 48 | 0 | 4 | 10, 5 |

The second fit uses a 48-unit turn for integer dates. Multiply by 60/48 if comparing the two. Its halfway mark at 24 is between $X_{10}=22$ and $X_{11}=31$. Its gaps at 18 are equal.

Run **python3 -IBS phases.py**. The reader reproduces every signed book from the archived opening and preparation on the 42 releases. It checks both fits on the 60 selected issues at 11 and 48 at 18, including paths through all other workers. For each dated issue it suffices to test the earliest reachable dated issue of the other worker. Strict agreement on this induced order extends to dates for every posting. Insert the remaining events in topological order, each after all its dated ancestors and before all its dated descendants, including newly dated events at each step.

The fits are retrospective. They answer an order question. Neither supplies an independent observation of elapsed time, a wave equation or a gravitational response.
