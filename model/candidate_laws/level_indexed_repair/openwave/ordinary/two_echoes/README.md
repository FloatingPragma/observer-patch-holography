# Two echoes with the same complete journal at X

**2a and 2b · OW-03 and OW-27 · [Reference law](../../../SPEC.md) · [Books](books.json.gz) · [Exact check](check.py)**

On two bounded Level 202 openings, registered observer X records **exactly the same journal**, including all three clock marks from P. Yet a calibration with fixed delays from the sender's last receipt requires X to describe its two intervals as equal in one trial and unequal in the other. No amount of X's own journal history resolves this conflict.

The comparison separates two timing assumptions. A fixed delay measured from a sender's last receipt includes its wait to issue. A fixed flight time measured from the actual issue lets that wait vary. We give dates satisfying the latter on every working contact. Neither assumption is part of the payment rule.

## Which event is missing from X's reading?

Use P = 0 with three working neighbours 3, X = 5 and 7 in increasing inlet order. All other doors lead to a collector. P starts with six units, X with four and the two side stations with one each. X and P are registered peers. Their first doors point to each other. Each side station sends its first payment to the collector. Only one points at P on its second payment. Exchange which one by changing just the two initial side doors. No later grants, commands or waits are imposed.

P pays through all three doors twice. Its first three issues leave three units. X's first payment raises this to four, enough for the next three issues. The second payment from X and one side payment then fund two further issues. X is first in each group. Each echo below pairs X's payment to P with P's next payment to X. Match the originals by directed ordinal. This pairs successive contacts without assigning an identity to a circulating unit. The side payment alone could fund P’s third issue to X. The comparison requires only the order of the records.

| What the readers can compare | 3 pays P | 7 pays P |
|---|---|---|
| X's complete word, including collector issues | 320132031 | 320132031 |
| P's marks delivered at X credits 1, 2, 3 | 0, 1, 3 | 0, 1, 3 |
| P's incoming order through its third credit | X, 3, X | X, X, 7 |
| P's credits at X's two arrivals | 1, 3 | 1, 2 |
| P's last credits when it replies | 1, 3 | 1, 3 |

The [reader](check.py) compares X's opening, contact keys, doors, clocks, packet labels, peer marks and peer's first gateway through settlement. P can distinguish the trials. The two readers can establish the order together by comparing P's receipt for X's second issue. X alone is missing precisely the distinction between the two possible positions of that receipt. The opening hands of the distant stations and P's own journal are outside the stipulated information at X.

### How many different journals?

The four plain star preparations above, including priority reversal, give **one X journal and four P journals**. Across the 24 preparations including the controls below, X has three distinct journals at Level 2 and four on the bounded 202 patch. One serialized journal occurs on both levels, giving six distinct byte descriptions or seven when the level is specified. P has 20 different journals. There are 20 different tuples of all working journals with level recorded. The native replay counts these separately from the supplied apparatus choices. Traversal order adds no records.

## A test that allows the delays to change between trials

Write $I_1,I_2$ for X's elapsed intervals from credit 1 to 2 and from 2 to 3. Every receipt tick has positive length. Assume that, on each direction between X and P, a delivery date is the date of the sender's last receipt plus a constant. Within a trial use one positive affine conversion per observer to a common additive time scale. Allow different offsets, origins and units in the other trial. Independent gains in opposite directions would change the equation. Let $b$ be the sum of the two constants in that trial.

For echo $j$, subtract X's sending credit date from the date of the reply at X. It gives $I_j=b+W_j$, where $W_j$ is the duration at P from receiving X to the last receipt before replying. This follows by adding the two delivery equations. The first echo always gives $I_1=b$. In the second echo P's records above give

$$
\frac{I_2}{I_1}=
\begin{cases}
1 & \text{if 3 paid P},\\
1+\delta & \text{if 7 paid P},
\end{cases}
\qquad
\delta=\frac{t_P(3)-t_P(2)}{I_1}>0
$$

with $\delta$ evaluated in the second trial. Reversing inlet order exchanges the two predictions. Any fixed calibration from X's own journal must predict the **same ratio** for both trials. Even the entire later journal and a separate overall scale per trial cannot help. The difference in the ratios is conditional on the delay premise. The extra intervening receipt is measured exactly. Its physical duration is open.

### How much change in the delays suffices?

Let $b_j$ include both directional costs on echo $j$, each taken from the last sending credit. Put $e=(b_2-b_1)/I_1$ separately in each trial. Equal ratios at X require $e_3-e_7=\delta$ in increasing inlet order, where the subscript names the side payer. Hence $\max(|e_3|,|e_7|)\ge\delta/2$. This requires no common first interval across the trials. The factor is sharp.

## Two explicit checks with fixed flight times

The following are examples of compatible dates in arbitrary units. All numbers are constructed. In the first example X receives at 1, 2, 3 and P receives X at $1+1/2$ and $2+1/2$. P's other incoming payment is at $2+1/4$ or $2+3/4$. The comparison of the actual waits is

| Span at P | Echo 1 | Echo 2, earlier side payment | Echo 2, later side payment |
|---|---:|---:|---:|
| From receipt of X to issue back to X | 5/16 | 5/16 | 5/16 |
| From last receipt to issue back to X | 5/16 | 5/16 | 1/16 |

Both outward flights to X take $3/16$ and each flight from X to P takes $2/16$. X's intervals are equal throughout. The intervening receipt shortens the wait measured from the last receipt.

For the second example add $2/16$ to every date strictly above $44/16$. No working flight crosses this threshold. This changes the interval ratio to $9/8$ on both trials, with $\delta=1/4$ and changes $e_3=1/8$, $e_7=-1/8$. Thus even a bound on varying total costs has to be more restrictive than half the added tick to exclude equal ratios.

The replay gives the complete dating. In sixteenths, P receives from a leaf after 16 times the number of payments already made to it plus 4, 8 or 12 according to its inlet position before X, at X or after X. P schedules issues in its recorded order at the next date congruent to $-3,-2,-1$ modulo 16 respectively for doors first, second and third in its cycle. The corresponding flights take 3, 2, 1. Each leaf receives at multiples of 16 by ordinal. The third door in P's cycle misses the third round when its next payment comes later, so that leaf's third receipt is at 64 if present. Leaf payments to P travel for 2. The dates of local collector issues and the two ends of every working payment are checked in order. This assignment is specific to these preparations.

## Controls and the smallest additional report

* On the three-register Level 2 path 7–0–33 the word at 7 alone would miss the change. Its **registered mark** at credit 3 changes from 2 to 3. That first experiment cannot exclude a rule using the full journal. The four-register experiment above keeps those marks fixed.
* On paths 25–2–37 at Level 2 and 9–2–11 on bounded 202 the outer observer has no registered mark. The same raw words and complete journals admit the same exclusion when the side payment follows X. Reversing priority removes the extra tick in both trials. The archive also includes 3–0–5, where the printed journal at 3 agrees but propagated reader marks differ. The result does not rely on that path.
* Put one label at 7 in the four-register experiment. It reaches X at credit 3 precisely when 7 made the second side payment. Every door and payment order stays fixed. Earlier X records agree. Given the inlet convention this single bit determines whether the extra P tick occurred. One bit is necessary and sufficient for that binary decision on these trials. Its duration still requires calibration.

Run `python3 -IBS check.py` for the comparisons and the two exact assignments. Run `python -IB acquire.py` with NumPy and a C compiler to reproduce the 24 native records in memory, each with both traversal orders. The first eight raw records preceded the full journal check. Acquisition verifies their digest. The test is on prepared absorbing apertures. A time standard for a rest frequency or for a light flight in reconstructed spacetime remains open.
