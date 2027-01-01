# Can a third observer time a return by comparing two records?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** Observer 131 measures a return against an earlier interval on its own clock. In the purchases below, two yes-or-no questions about what reached observer 264 and what came back predict whether the return should last **one, two or three** such intervals. The two answers were read on the native pair. **Converting them to durations requires a timing assumption.**

[Records and controls](check.py) · [Exact interval proof](duration.py) · [Local payment tests](local.py) · [A check through 96](../outer/README.md) · [Calibration before launch](../bridge/README.md)

**Which clock can test the assumption?** [Three earlier payments](PULSES.md) allow 131 and 170 to compare ratios on their own clocks. Equal pulse periods on both trains and a repeated delay on their shared direction are incompatible.

**What can 170 predict before the last pulse?** [Four signed entries](contact/README.md) determine the maximum number of payments along a path between two pulses. Observer 131 independently finds the same number. [Counting exchanges between 77 and 106](pendulum/README.md) agrees up to a factor of two until one buyer receives an extra unit.

## Three events

Use the [two-extra-buyer menu](../MENU.md) and the extensions below. Start at observer 18’s lifetime receipt 57 as in the [preparation](../../../../CLOCK.md#what-was-measured). Hereafter count lifetime receipts separately at each observer. An intake closes at the last of a consecutive run of receipts. An observer can recognize this retrospectively at its next issue or at settlement. Match the launches and arrivals by contact and payment ordinal.

1. **X** is the close at 131[57]. Its first service must include a payment to 170.
2. **Y** is the close containing 131’s next receipt from 170. Write $k$ for its credit. This is the reply from 170[46] on every book.
3. **Z** is the close containing 264’s first receipt from 215 after 264[14]. Write $z$ for its credit. A payment from 215 can be the first or the last receipt of an intake.

At Z ask whether 264 has received at least credit 57 from 131. Call this bit $P$. At Y ask whether 131 has received at least credit $z$ from 264. Call this bit $Q$. Each observer reads the other’s latest delivered credit from the registered stream. To compare them later 264 can specify $z$ and 131 can check its retained mark. No observer needs a shared origin or the order of unrelated services.

The reports directly test $X\prec Z$ and $Z\prec Y$ in the matched causal histories. At X, 131 has yet to hear Z. At Z, 264 has yet to hear Y. Thus when a bit is zero the corresponding events are incomparable in these books. A return with both bits set admits information passing from X through Z to Y. A return with both bits clear still reaches Y via 170. These statements concern the specified events. In these books 131 has heard Z by 131[62] and 264 has heard Y by 264[18]. This gives a later causal opportunity to compare. The native pair carries credit marks. Sending the two answers as new payloads would be a separate experiment.

## The prediction for 131

Let $T=[57,k]_{131}$, with $[i,j]_u$ denoting a duration between closes on $u$’s clock. Use the local reference $B=[28,29]_{131}$. On the domain below, assume consistent dates after constant positive conversions of local units and offsets. Let the positive delay between matched intake closes repeat on each directed contact **within a purchase**. Each direction and purchase may have a different delay. Require strictly ordered local closes. Then

$$
\frac{T}{B}=1+P+Q,\qquad [24,28]_{131}=4B.
$$

One can check this on 131’s own clock with an independent measurement of $T$ and $B$. The bits require no such measurement. The delay includes waiting and handling. A separate observable is needed to attribute any part of it to flight.

| $P$ | $Q$ | Two extra buyers | Three | Four | Predicted $T/B$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 7 | 7 | 7 | 1 |
| 0 | 1 | 20 | 79 | 97 | 2 |
| 1 | 0 | 110 | 294 | 522 | 2 |
| 1 | 1 | 61 | 280 | 859 | 3 |

The [phase comparison](../../../split/PHASE.md) gives an independent test if a steady local oscillator is available. A third of a turn over $B$ predicts one third, two thirds or zero modulo a full turn over $T$. The native registrations below contain no oscillator readings.

**Why comparison matters.** In A and C, compare 0-31 with 12-31. The [complete signed books of 131 and 170 and their reports of each other](../../../split/PHASE.md) agree. At Z, $P=1$ on both. Yet at 131[58] the registered mark from 264 is 15 versus 16, so $Q$ separates the outcomes. Now compare C/0-50 with C/12-50. Both yield 16 at 131[58]. At 264[16] the report of 131 is 54 versus 57, so $P$ separates them. These examples show why each question matters if one uses these two bits alone. They do not establish a minimum over every possible single report.

## Two local tests of the reports

These questions use the order of entries alone. Both have the same form. After the indicated credit, which comes first, the next receipt from a specified neighbour or the next issue to 215?

* At 170 after credit 43, use the next receipt from 131. Answering **receipt first** predicts $P=1$ at 264.
* At 264 after credit 14, use the next receipt from 215. Answering **receipt first** predicts $Q=1$ at 131.

The [local comparison](local.py) reproduces both registered answers on 2,664 purchases and 321 priority reversals. These tests were selected after looking at the paths. They involve the same underlying exchanges. They also give 264 a way to predict the interval with its own records alone. It knows its registered $P$ at Z and can tell whether it already paid 215 before the designated receipt. Checking $Q$ against the actual delivered mark still requires 131. These are inferences from records. In particular 264’s receipt need not precede the return when $Q=0$.

**Keep the pair from the same purchase.** Consider two equally weighted pairs of C preparations. All have $k=58,z=16$.

| Choices of extra buyers | Ordered pairs $(P,Q)$ | Conditional values of $T/B$ |
|---|---|---|
| 46-50 or 12-31 | $(0,0),(1,1)$ | 1 or 3 |
| 0-12 or 0-50 | $(1,0),(0,1)$ | 2 or 2 |

Each bit separately is fair on either selection and the mean duration ratio is two. The probability of exactly two changes from zero to one. Equivalently the observers can test the disagreement frequency of the two local answers directly, even without a duration calibration. This is a property of the paired answers, with explicit sampling weights. Other readings on the full books can distinguish the selections.

For arbitrary weights on the menu the probabilities of one, two and three rounds are respectively the joint masses at 00, at 01 plus 10, and at 11. The replacement by local order questions preserves these probabilities even after conditioning on any common recorded event of positive weight, because the replacement agrees purchase by purchase. This is a finite comparison relevant to [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/). It does not derive the weights or supply a change of quantum clock for gravitational constraints.

## Why the bits work on these books

Write $a,b,c$ for the sums of the two directed delays on 131–170, 170–215 and 215–264 respectively. The [replay](duration.py) eliminates the unknown delays on the resident arrows. It checks $a=B=[19,20]_{170}$ and $[24,28]_{131}=4a$. In the cases using $b$ it verifies $b=a$, and when $c$ is used it verifies $c=a$. It checks one further interval in the third case. The timing premises contain none of these numerical equalities.

* **Neither direction.** The route is X → 170[46] → Y, hence $T=a$.
* **Only X to Z.** The selected payments join X → 170[44 or 45] → 215[25] → 170[46] → Y. The exchange with 264 is outside this shorter return. Here $T=a+b$.
* **Only Z to Y.** X pays into 170[45]. The payment to 215 left at 170[44], before the arrival at 45. Follow 170[44] → 215[24] → Z → 215[25] → 170[46] → Y. Thus $T=a+b+c-[44,45]_{170}$. The last interval equals $a$ by the other payment equations. Subtraction compares recorded intervals. There is no path from X back to 170[44].
* **Both directions.** The six payments join X → 170[44 or 45] → 215[24] → Z → 215[25] → 170[46] → Y. Hence $T=a+b+c$.

These are identities on verified path shapes. Causal order by itself supplies no duration. For example, retain the signed records but stretch all times after X uniformly in an admissible assignment, allowing the contact delays to vary. Causal order and the two bits survive. $T/B$ changes.

For the exact check, follow paths in the undirected graph of matched closes, adding or subtracting the directed delay according to traversal. Each remaining arrow gives one linear relation. Integer elimination checks that the target differences vanish modulo these relations. The comparison first takes the resident readers within two contacts of the four path readers, then widens to three or four contacts when necessary. These sets contain 18, 26 or 36 readers. No optimality of the sets is assumed. [A different proof without 170](../outer/README.md) uses eight resident books on two C purchases.

For existence, the [capacity-corrected handoff count](../../chain/README.md) yields strictly ordered dates and unit differences on the matched resident arrows. This uses the signed books and a purchase marker. It recovers service order. An independent proper-time reading remains open. A [separate drift calculation](../drift/README.md) treats particular contrasts when delays vary.

## How the test changed

The first 198 signed panels were available before registration. From the identified paths we predicted that hearing 131[57] by 264[15] together with a report of 16 or more at the return would select all 61 three-round cases. It did. We then found the two-bit formula with **fixed** $z=16$. Freeze that rule and keep the earlier threshold at 15 as a separate control. Use all subsets of three, then four, of the twelve buyers for added grants on A, B and C. These signed purchases had already been studied for [a different question](../../../../pulse/NEXT.md). Their 264–131 registrations were new.

* On all 660 triples the fixed rule passed. On eleven, 131’s first payment after receipt 57 goes to 168, then its second goes to 170 in the same service. A diagnostic looking only at the first issue skipped these eleven. All were counted.
* On 1,485 quadruples the fixed rule passed **1,479**. In A and C with extras 0-12-27-44, 12-25-27-44 or 27-44-46-71, 264 replies to 215 at 15, then hears from 219 at 16. The later stop is outside the return. The rule predicts two where the matched interval spans three. Using the close of the actual intake gives $z=15$ on these six. This correction was made after disclosure.
* Freeze the revised event rule. Use all five-buyer subsets containing at least one of 12-27-44, 0-46-50 and 14-50-71. These include the difficult branch. Run 107 choices on each opening, then reverse the receiving priority at 264 throughout. The [new measurements](change.json.gz) cover 321 purchases at each priority. The incoming payment from 215 moves to a different receipt on **222**. The matched close graph, $k,z,P,Q$ and predicted ratio agree on all 321 pairs. The rule passed on all 321 at each priority. The bit counts at either priority are 0 for 00, 24 for 01, 87 for 10 and 210 for 11. The 321 reorders are controls on the same purchases. With the ordinary priority, fixing the stop at 16 would again miss 12 purchases.

## Reproduction

Run `python3 -IBS check.py`, `python3 -IBS duration.py` and `python3 -IBS local.py` here with Python 3.10 or newer. [The reader](trials.py) checks the signed book digests against the previous purchases where available. [The order check](check.py) reconstructs delivered post-purchase marks by matching each directed payment, checks both reports against the native readings and verifies the strict assignment. The native archive itself retains earlier delivered values where post-purchase ancestry cannot identify them. The ordinary and reversed five-buyer runs have identical close arrows, so one elimination covers both.

To repeat the native measurements with NumPy and the reference build tools, run `python3 -IB acquire.py` for the [pairs](pair.json.gz), `python3 -IB wider.py` for the [triples](wider.json.gz) and [quadruples](four.json.gz), then `python3 -IB change.py` for the five-buyer tests. Both service traversals must agree. The optional `--record` only creates missing archives.
