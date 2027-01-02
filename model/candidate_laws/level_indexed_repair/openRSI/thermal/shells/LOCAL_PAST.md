# Four answers at 23 between two receipts at 40

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 40 can enclose four distinct answers of 23 between **receipts 4 and 6**. The three changes add entries from only 21, 38 and 23 to the recorded past. Every new receipt in that added set has its matching issue inside it. This holds on all 28 trials even though the mark of 19 at 40 stays fixed at 123 on receipts 4, 5 and 6.

[Native balanced and simultaneous trials](extra_ten.json.gz) · [Native delayed grants](external.json.gz) · [Exact reader](local_past.py) · [Longer action tests](INTERVAL_ACTION.md)

## What is inside the comparison?

Use the [28 preparations](COMMON_WINDOW.md#one-question-in-every-preparation) of command one, zero shift and route, thresholds 113 and 118. At first clearance admit $N=40$ or $60$ units each at 21 and 38. O uses only this grant. E, M and L add one unit to 40 at the [five later cuts](EXTERNAL.md#what-the-laboratory-varied). X adds one at 10 simultaneously with the original grant. Compare both receipt priorities. Start every index at one after the purchase cut.

Write $u[i]$ for signed posting $i$ at $u$, counting issues and receipts. At 23 count [ends of completed updates](COMMITTED.md#which-stops-are-local). Ask for the previous and current signed entries, positive for receipts, negative for issues. No parity bit is needed here.

| Trial | End 21 | End 22 | End 23 | End 24 |
|---|---|---|---|---|
| O, E, M, L ordinary | $(10,38)$ | $(-10,-38)$ | $(-38,38)$ | $(38,-40)$ |
| O, E, M, L reversed | $(38,10)$ | $(-10,-38)$ | $(-38,38)$ | $(38,-40)$ |
| X either priority | $(-10,38)$ | $(38,-38)$ | $(-38,38)$ | $(38,-40)$ |

Let $P_j$ contain the posting at end $j$ and its past under local posting order and matched payments in order on each directed link. Call $P_b\setminus P_a$ the **added past**. For ends 21 to 24 it consists exactly of these postings.

| Book | O, E, M, L | X |
|---|---|---|
| 21 | 44–47 | 44–47 |
| 38 | 47–51 | 47–51 |
| 23 | 29–32 | 30–32 |

There are four internal payments, two issues to collectors, and three outgoing payments in the first column or two in X. There is **no incoming matched payment**. After end 21 the sole receipt at 23 is $38[51]\to23[31]$. It carries exactly the counts 23 knows at end 21. Posting 32 at 23 pays receipt 6 of 40.

The first stop and every added posting follow receipt 4 at 40 and precede receipt 6. This is stronger than checking the stops alone. It is also distinct from taking the causal diamond of the stops. For example, none of the four added postings at 21 follows the first stop under these edges. Each book has an earlier local history supplying its first added posting. A boundary of the added past can split a sending visit.

Among all intervals of at least four consecutive ends in 17 through 43, **only 21 through 24** have no incoming matched payment on every trial. For each start, mark the receipts outside its past whose matching issues lie inside that past. The first end whose past contains any of those receipts excludes itself and every later end. The [reader](local_past.py) intersects the surviving choices over the trials.

## A second four-answer comparison and a control

For O and all five delayed cuts, ends 33 to 36 are postings 45 through 48. At either priority the answers are

```math
 (-40,38),\quad (38,-10),\quad (-10,38),\quad (38,-38).
```

The added past consists of **eleven postings**. They are 71–74 at 21, 74–77 at 38 and 46–48 at 23. Three payments are internal, three go out and two issues reach collectors. Again none enters. The only receipt at 23 after the first stop is $38[77]\to23[47]$. The first stop and all eleven postings lie between 19's receipts 5 and 10 and between 40's receipts 4 and 9.

**X breaks this restriction.** It preserves the first two answers and the counts known at 23 throughout these four ends compared with O. But $10[24]$ also arrives at end 35. It is posting 47 or 48 according to priority. End 35 answers $(10,38)$ or $(38,10)$, and end 36 answers $(-38,-40)$. Three payments enter the added past, one from 8 to 3 and two from 23 to 10. The [two endpoint books and marks](EXTRA_TEN.md) agree through clearance in O and X.

**Eight answers with one more book.** For E and M at both priorities start at end 29 and stop at 36. All eight signed pairs differ within each trial. The same two endpoint intervals enclose the first stop and the entire added past. No matched payment enters. Its postings are 37–40 at 8, 62–74 at 21, 65–77 at 38 and 41–48 at 23 in E or 40–48 there in M. The extra grant to 40 precedes the first stop and belongs in any account of how it was prepared.

## What the payment marks say at each stop

Every [working payment](../../../SPEC.md#observer-notebooks-and-agreement) propagates the greatest counts known for 19 and 40. Here are the counts at 23 in that order. Each row gives the pair at **end 17** and every subsequent change through end 43. An entry $j:(a,b)$ uses the completed end number $j$. Counts retain the opening offsets. The archives store the opposite count at 19 and 40. The values at 23 are reconstructed from the matched books and opening counts. The reconstruction also reproduces both archived streams in full.

| Trial | End 17 and changes |
|---|---|
| O | $17:(123,126),\ 25:(126,126),\ 31:(126,129),\ 41:(129,129),\ 43:(129,132)$ |
| E | $17:(123,126),\ 25:(126,126),\ 27:(126,128),\ 39:(126,131),\ 41:(129,131)$ |
| M | $17:(123,126),\ 25:(126,126),\ 29:(126,128),\ 39:(126,131),\ 41:(129,131)$ |
| L | $17:(123,126),\ 25:(126,126),\ 31:(126,129),\ 39:(126,131),\ 41:(129,131)$ |
| X | $17:(123,126),\ 25:(126,126),\ 29:(126,129),\ 37:(129,129),\ 43:(129,132)$ |

For example, 23 distinguishes E from L by the count of 40 at end 33 while giving exactly the same four signed answers. Conversely the count at end 35 misses the change from O to X. Equality of marks alone cannot certify the restriction on incoming payments.

## Which interventions preserve the answers?

For either three-book comparison, take the service boundary just after the first completed update at 23. This is a laboratory cut. By the [prefix check](COMMON_WINDOW.md#one-question-in-every-preparation) the first 48 ends each occur on consecutive half-services and both donors pay three on each visit. At this cut the signed prefixes of 21 and 38 end at 45 and 47 for the first comparison, 72 and 74 for the second. Subtracting payments from receipts plus grants leaves each donor at least three spendable units.

A sufficient local record for predicting the next three answers at 23 consists of the first answer, its spendable balance and next door, no direct grant there and the **complete** list of arrivals in its intervening intake. At end 21 it has two units and pays 10 then 38, or in X one unit and pays 38. At end 33 on O, E, M and L it has one and pays 10. In each case it then receives once from 38 alone and pays one unit at its next door. To reproduce marks as well, keep the two prior counts and those carried by the receipt. The list must exclude extra arrivals. The absence of a payment edge in one history cannot prove absence under an intervention.

**A sufficient guarantee without prescribing the list.** Starting at that cut, allow arbitrary further nonnegative grants to 19, 8, 21 or 38 within the service limits. Leave the other grants, priority and service rule fixed. The following three answers and their counts at 23 cannot change.

1. On the next visit 23 pays as above. Observer 21 spends the maximum and its payment to 38 carries the same counts. The other possible payer of 38 is 23. The inputs to 10 are from 23 and 3, and the only input to 40 is from 23. The choices at 3 are unchanged on this visit even if new funds reach 8.
2. On the return, 38 spends the maximum and pays 23 exactly once with the same counts. The choices of 10 and 40 are unchanged, so neither pays 23. No other door can pay it.
3. The next issue at 23 therefore agrees. The argument concerns these answers only. It does not preserve an arbitrary later end, a supporting clock or the length of either enclosing interval.

**Where this guarantee fails.** Instead give a new grant to 40 alone just after the first stop. It has paid out every received or granted unit by that cut. Its door sequence from the opening is 23, collector, collector, repeating. Its next intake before returning is empty because 23 does not pay it on the next visit. At end 21 it has made five issues, so two new units are necessary and sufficient to add a payment at end 23. At end 33 it has made eight in O and nine in E, M and L. Two units in O or one in the delayed trials then add a payment at end 35. Each added payment changes the signed pair under either priority. These thresholds follow from the rule on the recorded prefixes. The archives do not contain these further interventions.

## What can be weighed?

With a [single passive detector](../../phase_marks/SIX_READINGS.md#the-sharp-bound) on identical independently stopped autonomous copies, reproducible dates and certain answers, the four stops require $ET\ge9\pi\hbar/4$. For the [eight stops](../../phase_marks/EIGHT.md) the lower bound is $49\pi\hbar/8$. Here $T$ is the corresponding duration at 23 and $E$ the mean excitation above a lower bound of the time-independent generator, including all control, timing, memory and power. Reading a completed update live is an extra premise. The stop provides no date or index to the detector.

For the [gravitational comparison](INTERVAL_ACTION.md#from-a-local-reading-to-a-source-bound), the books narrow which payments and prior resources to trace. Neither absence of incoming payments nor the enclosure of the postings establishes that the entire detector operates inside the weighed region. Earlier holdings, memory, power for control or exclusion of other arrivals, outgoing transfers and collector absorption can matter. The active region, its density and lapse, its coverage of the same action and the station's calibrated duration require separate evidence. The signed records alone give no geometric location or mass.

Run `python3 -IBS local_past.py` here. It reads the two archives without starting a service.
