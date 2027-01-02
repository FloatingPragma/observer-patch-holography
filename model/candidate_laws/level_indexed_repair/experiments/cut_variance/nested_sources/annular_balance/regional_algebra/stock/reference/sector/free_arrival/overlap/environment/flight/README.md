# Which earlier reports predict the next trip?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1522.** Observer 226 issues one unmarked payment after the [two adjustments](../README.md) clear. Observer 389 names the first neighbour that pays it. Observer 226 lists its own incoming payments. Across the 640 preparations, 145 interior observers can have identical histories and still give different answers about the next trip. Three additional books resolve all such cases on this menu.

## Four predictions and a control

Repeat the [paired experiment](../pair/README.md) with A = grants to 0 and 4, B adding 9, then X = 185 or Y = 187. Clear each adjustment. With no reporting bits or further instructions during the flight, release one unit at 226. The four cases below start with **identical** signed preparation records at 226. The prior record at 389 can distinguish A from B. Each observer’s prior distribution and even the distribution of its records jointly with its immediate neighbours stay fixed under the change of weights below.

| Earlier settings | First payers at 2, 32, 74, 144 | First payer at 389 on the trip | All incoming payers at 226 on the trip | First receipt at 226 after 389 was reached |
|---|---|---:|---|---:|
| AX | 1, 55, 49, 185 | 328 | 277, 191, 181 | 1 |
| AY | 1, 55, 49, 187 | 328 | 277 | 1 |
| BX | 9, 55, 49, 185 | 454 | 277, 191, 181, 277 | 2 |
| BY | 9, 55, 49, 187 | 328 | 277, 181, 191, 277 | 4 |

The second column uses only first receipts since warm enrollment. Each tuple occurs exactly once on the entire preparation menu. It selects the trial without naming either grant. The last column counts receipts on 226’s own list starting with the launch. Identifying which follows the first visit to 389 requires matching the single surplus through the intervening observers’ books. For example, on BY the first and fourth payers at 226 are both 277. The sender alone cannot certify the visit.

For a comparison the receivers can each make locally, take the event E that **226’s second payer is 181**, and F that **389’s first payer is 328**. Start with equal weights and move probability $t/640$ from AY to AX and from BX to BY, leaving the other 636 probabilities fixed. For $|t|\le1$ the exact probabilities on this menu are

$$
640P(E)=303+t,\quad 640P(F)=217+t,\quad 640P(E,F)=165+t .
$$

The [separate shipment](../delivered/README.md) gives the fraction $r=(5+t)/10$ from first payers at 2 and 55. On this family each of the three probabilities changes by $(r-1/2)/64$. Those messages were absent from the trip trials. The comparison uses shared preparations across independent repetitions. Final clearance identifies missing receipts.

**Change just the outside pair to 105 and 113.** The same $r$ and the same changes in the three complete regional Shannon entropies occur for every $t$. At depth 6 each opposite-weight pair cancels within one class. At depths 7 and 8 the four affected classes have sizes 5,1,3,1 and 1,1,1,1 respectively in **both** comparisons. But now the two alternatives at each fixed A or B have identical new payer sequences at 226 and 389. The first payer at 389 is 450 at A and 454 at B. Neither setting returns to 226 after the visit. All three probability changes are zero. The earlier reports of 74 and 144 distinguish the controls with pairs (105,109) and (55,109).

Thus no function of the three entropy changes and $r$ alone predicts this response on both families. This concerns the stated statistics. Other information about the source and path remains in the records. As a second control, launch instead from 144 on the first four preparations. The first payers at 389 become 328,328,454,454 and the matched returns to 144 occur at 1,1,1,2. Only the latter distribution changes.

## Why three additional observers?

Take as the answer the two entire lists of incoming payers on the trip and the matched return number, allowing absence. Group preparations by their full interior records up to depth 8. Equivalently use the [reduced report](../rim/README.md) on this opening. Among 590 classes there are 100 unordered same-class pairs. Exactly 50 pairs have different answers. Even adding the two prior books of 226 and 389 leaves 12 conflicting pairs. With 0 alone funded first, then 185 or 187, those prior books match while the second payers at 226 are 191 and 181.

For each of the 6,426 working observers mark the conflicting pairs that its own paid book distinguishes. There are 24 distinct nonempty sets. The union of any two misses at least one pair. **45, 191 and 195** together cover all 50. The resulting 614 classes each have one answer, so even a complete table of the trip readings leaves some preparations unresolved. This is a minimum for a fixed panel adding local signed books to the depth-8 comparison. It assumes the fixed preparation catalogue. It makes no assertion about adaptive questions or other instruments.

## Evidence and scope

The launch and listener were chosen by scanning continuations of earlier books. The four main contact and return predictions and the 144 control were specified before native execution. The reporting panel and two local indicators were chosen retrospectively. This checks the law’s consequences on a known set of preparations. There is no out-of-sample estimate here.

[Replay](read.py) builds all predicted words from earlier records and the next-door rule for a lone surplus before reading the [new archive](trips.json.gz). All 664,546 transfers across 640 launches at 226 and eight controls at 144 agree, including absorption. Both service priorities agree on the eight selected preparations at each launcher. Reproduce with `python3 -IBS read.py` or repeat native settlement with `python3 -IB acquire.py` in the model environment.

The records give a change in contact and a change in return order. Identifying bending or a Shapiro delay needs calibrated bearings and flight durations for the same source. A contact number carries no angle. Waiting and changes in route remain alternatives. No mechanical force, light standard or strength was inferred.
