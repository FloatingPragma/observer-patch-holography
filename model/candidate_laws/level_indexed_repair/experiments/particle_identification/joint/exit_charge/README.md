# A signed work reading follows one free surplus for two transfers

On one connected Level 202 ring, a single grant carried **+⅓** through three successive working stations. A grant of the same size on the opposite side carried **−⅓**. At each of the first two handoffs, the entire signed change measured against the dark opening moved to the recipient together with the sole extra unit. On the **third** handoff the unit changed sign under this meter and left a signed difference at the preceding station. These are exact real-valued readings in a chosen differential of separately payable tasks. [Protocol](PLAN.md) · [Paid science and price records](books.json.gz)

A returning flight keeps the entire calibrated sign through four payments into a catcher. The same middle observer measures it on both visits. Turning one door preserves the first two tickets, then delivers the work at a different signed price and leaves the balance at the turn. [Return, diversion and both local clocks](return_clock/README.md)

### What sets the sign and scale?

Six working stations form a ring, initially with one resident each. Each has its own initially empty exterior catcher. Ordinary service follows a single surplus until its first exterior capture. The six catchers have 18 distinct potential payees. For the signed meter, put each payee in a fixed positive or negative group. On three equally enrolled copies, physically aim each catcher at its first, second or third payee **before launch**. Once the science run clears, let each catcher attempt its first task on a fresh copy, adding a grant only after it cannot pay. All 18 tasks cost **two grants** in the dark. Putting one grant directly at any chosen catcher reduces all three of its prices to **one**, each confirmed by the actual payee. Turning the catchers preserves every scientific issue and receipt in the new acquisitions.

| Ring or exit index | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Positive / negative payees at exit | 3/0 | 2/1 | 3/0 | 0/3 | 1/2 | 0/3 |
| Signed saving for a deposit at exit | 1 | ⅓ | 1 | −1 | −⅓ | −1 |
| Mean signed exit reading from ring launch | ⅓ | ⅓ | ⅓ | −⅓ | −⅓ | −⅓ |

The first row is the supplied detector wiring. The second subtracts negative-group savings from positive-group savings and averages over the three repeats. One deposit always saves one grant per copy. This gain calibration uses ordinary, equally priced tasks throughout. [All bilateral first-task receipts](tasks.json.gz)

The last row comes from **1,920 earlier launches**, 320 per ring station. The ensemble is selected from the opening doors alone. Its six exit counters and balanced three-door payment totals were recorded before this comparison. Multiply the measured exit fractions by the independently calibrated second row and sum. Calling the resulting interior response $q_i$ and the boundary reading $w_i$, the recorded rows satisfy $3q_i=q_{i-1}+q_{i+1}+w_i$ on the physical cycle. This equation with the six fixed exits has a unique solution by the maximum principle. Individual exits can differ from the launch mean. [Original exit books and enrollment](../../charge/buried_target/README.md)

### Which part of the signed reading moves?

At a working site with holding $n$, next door $h$ and neighbour $v$ on that door, use the local reading $nq_u+b_u(h)$, with $b_u(0)=0$ and $b_u(h+1)-b_u(h)=q_u-q_v$. The measured three-door equation makes $b_u$ periodic. Each scientific issue to $v$ decreases the payer’s reading by exactly $q_v$ and increases the recipient’s by the same amount. At an exit use its occupied holding times $w_i$. Thus the sum is exactly conserved after launch, up to first capture. When two successive $q$ values agree, the payer’s door contribution stays unchanged and the full increment travels with the extra holding. [General transfer identity](../../charge/CLASSIFICATION.md)

We purchased tasks on all three doors at all twelve stations on copies of every scientific cut. The least price and its payee recover the holding and next door, independently of reconstructing the change from the scientific tickets. On each listed path the middle station and the end station receive on their own first credits. The reverse guides reproduce the reading with the direction of travel reversed.

| Signed reading | Forward path of the first two transfers | Reverse path |
| --- | --- | --- |
| +⅓ | 32670721 → 33358336 → 33363969 | 33363969 → 33358336 → 32670721 |
| −⅓ | 33360896 → 32674305 → 32676864 | 32676864 → 32674305 → 33360896 |

Both forward launches use the **same** ready doors on one connected ring. That opening was excluded from the 320 used to calibrate the interior response. The reverse opening was included; its cut-by-cut price panels are new. At the third handoff in all four runs, if the launch reading was $s$, the payer keeps $2s$ and the new recipient carries $-s$. The signed total still equals $s$. No additional science grant is admitted en route. The indices count compared contacts; their separation in proper time is uncalibrated.

**Controls.** A dark opening pays nothing. On a directly outward opening, one grant at 0 gives one capture at the positive exit, and one at 3 gives one at the negative exit. Funding both gives **two captures with zero net signed exit reading**. A different, equal-weight selection of terminal work with boundary values $(1,1,0,-1,-1,0)$ gives interior values $(½,½,0,-½,-½,0)$ on the same exit books. It retains a signed increment for one forward handoff and loses it on the second. The readings select what the specified detector measures on this guide. Ordinary electric charge would require an independent electrical response to the tracked excitation. The grounded full-sphere classification, which identifies every collector with the same boundary value, addresses a different observable.

Run `python3 -IBS read.py` to check the 18 standards, the six measured exit rows, all paired science tickets, local price panels and both meters. Run `python3 -IB acquire.py` with the law’s dependencies for native reacquisition. Collars of three and six physical contacts give identical books. Ring and detector sites are working sites on the prepared complete Level 202 sphere; the empty exterior and the stopping rule prevent any further ordinary issue from the catchers. [Reader](read.py) · [Acquisition](acquire.py)

The same four flights carry a second independently readable signed change. On its first handoff the five-valued meter leaves twice the incident sign at the sender and sends the opposite sign onward. Six exterior observers can read this difference after capture. [Fivefold reading and its calibration](cyclic/README.md)
