# How long does 18 take to answer 35?

**2a and 2b · OPH-09, OW-26 and OW-27.** Observer 35 receives the same ordinary payments in the same order on all nine grants. Between its receipts 38 and 39 the answering path takes eight transfers in A and C but just two in B. If every flight and every wait costs at least one unit and matched costs repeat as specified below, the direct reply at 18 in B needs **at least 13 units of handling** to keep the same interval ratio at 35. Using the clock that doubles that ratio in B raises the minimum to **41**. Both bounds are sharp for these comparisons. The records supply the two candidate clocks. They do not establish which measures elapsed time.

[One-grant preparations](RADAR.md) · [Clock spread](SPREAD.md) · [Registered reports](at35.json.gz) · [Exact replay](window.py) · [Native repeat](receipts_native.py)

## A prediction before the grant

Use level-indexed repair v0.1, bounded Level 202, seed 1477. In the [enrolled openings](RADAR.md#a-prediction-from-exterior-readings), A and B admit $(3,3,0)$ and $(4,1,1)$ respectively at 5, 12 and 25. They agree on the total and first moment. The earlier exterior reports identify these profiles before the new grant. C is the routed replacement for A. On fresh copies, before the alternating train at 7 and 20, give one unit to 81, 33 or 52 at its respective credit 22, 50 or 34. Use both service orders.

The last issue on 18's own book distinguishes the routes before release. Its doors cycle through $(7,35,9)$. A and C end after 54 issues, the last to 35, so the next goes to 9. B ends after 56 issues, the last to 7, so the next goes to 35. Each grant first visits 18 on a payment from 35. The [full route calculation](radar.py) checks the resulting chain against the signed books through settlement.

At 35 the first three receipts after launch have credits 37, 38 and 39. From 37 to 38 every grant follows the same reference path,
$$
35\to56\to83\to56\to37\to58\to87\to60\to87\to58\to37\to20\to37\to56\to35 .
$$
From 38 to 39, the two paths are
$$
\begin{aligned}
\text{A and C}\quad &35\to18\to9\to18\to7\to16\to7\to18\to35,\\
\text{B}\quad &35\to18\to35 .
\end{aligned}
$$
The first and last flights match by directed ticket ordinal, number 13 from 35 to 18 and number 19 back. The two gaps use the same local endpoints in every exposure.

## Two readings at the same endpoints

Write $M_u(j)$ for the latest credit of $u$ reported at 35's receipt $j$. Use a separate copy for each registration. Verify the ordinary words on those copies before comparing the marks. The archive and the reconstruction by local order and matched payments agree in both directions on all five registrations.

| Reporter $u$ | A and C at 37, 38, 39 | B at 37, 38, 39 |
|---|---|---|
| 56 | 21, 24, 24 | 21, 24, 24 |
| 18 | 53, 53, 56 | 53, 53, 56 |
| 0 | 142, 142, 145 | 142, 142, 148 |
| 42 | 61, 61, 62 | 61, 61, 64 |
| 16 when 81 or 33 launches | 81, 81, 82 | 81, 81, 82 |
| 16 when 52 launches | 79, 79, 82 | 79, 79, 82 |

For each fixed launcher all five report histories at 35 agree across openings through credit 38. With 0 or 42 registered the first difference is at 39. With the other three partners no difference appears through 40. The opposite view can differ. At 18's own receipts 54, 55 and 56, the latest credits of 35 are $(38,38,38)$ in A and C and $(36,36,38)$ in B.

Use the sum $M_{56}+M_{18}$ as a proposed clock on these three endpoints. Its successive advances are 3 and 3 throughout. Choosing $M_{56}+M_0$ instead gives 3 and 3 in A and C, then 3 and 6 in B. In general take
$$
 M_{56}+(1-\theta)M_{18}+\theta M_0,\qquad 0\le\theta\le1 .
$$
The second advance divided by the first is 1 in A and C and $1+\theta$ in B. This is a specified comparison of records from matched copies. It does not require simultaneous registration. Using the result as a duration ratio is an additional hypothesis.

## A sharp handling bound

Fix a launcher. Price each receipt-to-receipt gap by the sum of all its flights and waits, including the initial wait from receipt to issue. Assume a common comparison unit, flight costs at least $f>0$ and handling costs at least $h\ge0$. Require only two totals to repeat between openings.

* $R$ is the reference from 37 to 38. It includes fourteen flights and fourteen waits.
* $P$ covers the turn $56\to35\to18$ at receipt 38 and the two matching flights to and from 18.

These totals repeat, for example, with a common price for each directed ticket ordinal and a wait determined by the turn and the reader's earlier ordinary signed history in [the recorded comparison](BALANCE.md). The replay checks the identities of the corresponding tickets and turn histories. The waits inside the two different paths at 18 need not be equal.

Write $E$ for the remainder of the longer path after removing $P$. This includes six flights and seven waits, three at 18, two at 7, one at 9 and one at 16. Let $w$ be the wait at 18 on the direct return in B. The proposed clock ratios give
$$
 P+E=R,\qquad P+w=(1+\theta)R,\qquad
 w=E+\theta R\ge(6+14\theta)f+(7+14\theta)h .
$$
Thus $w$ exceeds the sum of the three longer-path waits at 18. A fixed sum of a nonnegative incoming-door cost and a nonnegative outgoing-door cost at 18 cannot do this. The longer route includes the same incoming door at its first turn and the same outgoing door at its last.

For equality, price every flight at $f$ and all turns at $h$ except the following two.

| Turn | Wait |
|---|---:|
| $56\to35\to18$ | $6f+7h$ |
| $35\to18\to35$ | $(6+14\theta)f+(7+14\theta)h$ |

Then $R=14(f+h)$ and both equations hold for every launcher. At $f=h=\lambda$ the direct wait is at least $13\lambda$ or $41\lambda$ for the two clocks. If only flights have a positive floor and zero waits are allowed, the corresponding minima are $6f$ and $20f$.

## When did 18 learn the news?

The [last issue check](last_issue.py) follows each numbered payment to the matching receipt. At every receipt it retains the larger of the issue ordinals that the receiver and the sender already know, separately for each reporter. At an issue the reporter attaches its own new ordinal and the number of receipts so far. The second coordinate reproduces the registered counts. The first is inferred from the signed orders.

On all three launches 35 learns of the following issues from 0 and 42. The last two columns locate those same issues in 18's history.

| Opening | From 0 at 35's 37,38,39 | From 42 at 35's 37,38,39 | First reach 18 | Payment into 18 |
|---|---|---|---|---|
| A and C | 143,143,146 | 61,61,62 | 56 during the grant | issue 96 of 7 |
| B | 143,143,149 | 61,61,64 | 54 before the grant | issue 96 of 7 |

The origin issues in both rows precede the grant. At 7, receipt 94 comes from 0's issue 146. Receipt 95 comes from 18 on A and C, from 0's issue 149 on B. On B, 7 has already sent issue 96 before the grant. At 18, the receipts of issue 96 from 7 and issue 38 from 35 trade places around receipt 55. In every case 18 replies to 35 with issue 57 after 56 receipts. Thus the changed counts at 35 survive counting the reporters' issues. The same final reply carries different earlier news.

This order also explains the [bit at 52](RECEIPTS.md) on its own launch. At 7's receipts 94,95,96 the latest issues of 33 are 46,48,49 on A and C and 46,50,50 on B. From 7 the last of these travels with issue 96 to 18, then issue 57 to 35 and issue 39 to 52. Each origin issue has the same number of preceding receipts as its ordinal. At 52's next receipt the direct issue 51 from 33 erases the difference. All of this can happen with the same flight times on both openings.

## What would distinguish travel from handling?

Drop repeatability of one flight. In the unit example keep the wait at 35 at 13, restore the direct wait at 18 to one, and price just ticket 13 from 35 to 18 in B at $13+28\theta$. All the tested ratios at 35 still hold. An independent bound on that flight or on the wait from receipt 56 at 18 to its reply would separate the two accounts. More generally, if the common totals drift, the exact correction to $E+\theta R_B$ is $(R_B-R_A)+(P_A-P_B)$. A choice of clock, fixed travel and an identification of the source with gravitational stress are separate physical premises.

Run `python3 -IBS window.py`. In the model environment `python -IB receipts_native.py` repeats the acquisitions at 52 and 35 on both service orders and compares the uncompressed archives byte for byte.

[An enabled issue at 35](parallel/README.md) tests all these clock mixtures on funded histories that agree through dispatch.
