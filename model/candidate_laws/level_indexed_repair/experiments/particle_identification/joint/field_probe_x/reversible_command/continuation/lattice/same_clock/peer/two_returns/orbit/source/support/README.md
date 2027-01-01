# Two replies tell H when the detector model fits

**2a and 2b · A check before using detector outcomes.** On the [32 slow-branch releases](../README.md), H counts receipts from P. Each marked reply from X carries a record from three such receipts earlier. Compare the three steps of an early reply with the three steps of a later reply, reducing their end counts modulo the eight-contact recurrence. **The two lists share a step exactly when the [calibrated positive model](../../../../choice/trine/quarter/PROOF.md) fits the whole exterior detector record.** This holds for all 64 later reports. No length of a step in seconds enters.

| Units at S | Shift of P's slow strip | Early and late X reply dates at H = 662999 | Shared steps | Sum of positive Z, L and R fractions |
|---:|---:|---|---:|---:|
| 0 | 1 | 15 then 46, 54 | 2 | 3/2 |
| 1 | −1 | 15 then 48, 56 | 2 | 3/2 |
| 2 | −3 | 15 then 42, 50 | 0 | 5/4 |
| 3 | 3 | 15 then 44, 52 | 0 | 5/4 |

All dates are one lower at H = 1728345. For example the steps through 15 end at 13, 14, 15. Those through 46 end at 44, 45, 46. Modulo eight they share 5 and 6. Touching at an endpoint contributes no step. H compares phases on its own book. The two intervals happened at different contacts.

## Why it works

Use exactly the [staged source and detector](../DETECTOR.md#how-to-reproduce-the-source). P counts triples of its outgoing payments, F counts its receipts from P. The supplied correspondence pairs eight samples in those separate lists. The grant schedule leaves F's split codes at $1,5,6,2,1,5,7,7$. P toggles the initial sign when S answers identically three P turns apart. Its eight bits are a left rotation of **11001111** by the measured slow shift $a$.

**P and F can make the decision too.** Count disagreements $m$ in P's two positions paired with F's stationary codes 7. Write $d=\min(a,8-a)$ for $a$ reduced to 0 through 7. The two zeros start at indices 2 and 3, numbered from zero. After rotation their overlap with indices 6 and 7 is $m=\max(0,d-2)$. Independently, the X report dates on H's book satisfy $q+a=q_0$ modulo eight. Both replies cover three steps, so their overlap has size $\max(0,3-d)$. It is positive exactly when $m=0$.

**Necessity.** For setting $s$, split $v$ and toggle $b$, the sign product is $(-1)^{b+s\cdot v}$, using binary digits. At setting 3, called D, the split parities are **11111100**. Its two zeros overlap P's zeros $m$ times, so the mean D is $m/2$. For every split here the products obey $Z+L+R=M+N+Z=-D$ by direct substitution. Thus each triple of positive fractions sums to $3/2-m/4$. A positive matrix model keeping the original sharp trines and identifying indistinguishable balanced mixtures requires both sums to be $3/2$. This excludes $m>0$ on that support.

**Sufficiency on these rotations.** With lower-case letters for the signed means, use the three Pauli coordinates $(z,(l-r)/\sqrt3,(m_M-n)/\sqrt3)$, where $m_M$ is the M mean. On the five allowed shifts the squared length is $1-d/3$, and settings 3, 5 and 6 have means $0,z/2,z/2$. The [reader](read.py) checks these finite sums for every rotation. This gives a state on the original three directions, with its negative vector for the opposite preparation.

For each sample the four recorded orientations give each allowed sign triple of the required parity once. A particular triple of product $p$ therefore occurs with probability $(1+p\,c_s)/8$ for signed mean $c_s$. The straight writer's exterior books at a fixed setting depend only on this triple. The replay compares the entire joint distribution, including both signs of every preparation, at all eight settings on Level 4 and both bounded Level 202 detector placements. It also checks the final mask-5 event at N. The staged controller and the equal counting of orientations matter.

## Controls and scope

* The [earlier records](../books.json.gz) supply 32 home releases and 32 restored by eight units at F. All give $a=0$ and pass the P and F check. They registered Y instead of X, so the H test uses only the [slow records](../slow.json.gz).
* The shifts $2,4,6$ are rotation controls. No new X reports were taken there. Across all 28 ways to place two zeros, only nine fit the fixed eight effects. For example **01011111** passes the last-two-position check but gives means $-3/4,1/4$ at settings 5 and 6 where both should give $-1/4$. This explains the restriction to rotations.
* The observed overlap is an independent way to check compatibility on this preparation. The law also permits the failing allocations. The comparison gives no reason to exclude them, and establishes no physical selection of a positive representation or equal durations.

Run **python3 -IBS read.py** for the archived readings and **python3 -IBS test_support.py** for the [tests](test_support.py). The reader uses the earlier standard-library routines for the clocks and detector. The [source replay](../verify.py) separately checks settlement.
