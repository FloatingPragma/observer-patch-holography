# Twenty-one readings in one release

**2a and 2b · [Level-indexed repair](../../../SPEC.md) · [Books](books.json.gz) · [Reader](check.py)**

A counts payments from P. For every 21 such payments after a short opening interval, A, B and C compare **21 different triples of their last numbered doors, once each**. A takes 24 receipts in total, B takes nine and C takes three. A hears back from B after gaps of **6, 9 and 9 of A's own receipts**, in cyclic order. Given the numbered door order, A can use seven earlier attempts to predict whether the next trip to B reaches C and which numbered door C will use if it does.

There is one deposit at opening. The service rule supplies all the trips and their frequencies. No buyer chooses where or when to pay next. This removes the random choice of donor used to sample [a four-station apparatus](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/README.md) on a different graph. The result is specific to a path with absorbing sides.

## Who measures what?

Keep five working registers on an induced path T–P–A–B–C. Direct every other door to a collector, keeping its door number. Each register holds one unit, T has 600 extra, and all labels are blank. Use the existing ordered doors and both orders of receiving. There is no later funding or command.

| Opening | T | P | A | B | C |
|---|---:|---:|---:|---:|---:|
| Level 2 | 25 | 2 | 7 | 0 | 33 |
| Bounded Level 202 | 19 | 8 | 3 | 0 | 5 |
| Bounded Level 202 | 134 | 101 | 76 | 107 | 138 |

These are compact registers. The archive includes the physical triangle names and lanes. The path, absorbing boundary and opening stock are supplied. The two Level 202 paths use the frozen patch. Neither is a whole sphere.

Each payment on a working contact has two originals. Match them by sender, receiver and ordinal along that direction. At A, open a trip at each P receipt and close its local record just before the next. B and C follow the matched payments in order. At each entrance compare the **preceding** numbered issues at A, B and C, carrying the last observed door forward if a reader saw no further traffic. No observer needs another's time zero. Two doors to the collector are distinguishable in the payer's own book.

### Why trips can be matched

The following argument uses the order of service in the [specification](../../../SPEC.md). It assigns no duration to a service. P, A, B and C start with no surplus. Each receives at most two units between visits, at most one per neighbour, so each spends its entire surplus on its next visit.

A single entry from P can pay along at most A–B–C–B–A before leaving the three readers. Each turn back meets a door that has advanced. To check separation inductively, call the issue at P visit 0 and count alternating lanes. If A first pays P or the collector, it finishes at 1 before any further entry. Suppose instead A first pays B. We claim that P paid A **last** in visit 0.

Otherwise P paid twice there, first to A. One incoming unit must have come from A. It cannot be from a first trip still to begin. If A had just paid P after a return from B, its two successive doors were B then P, so the next door would be the collector. If A paid P directly, the preceding P entry was at the preceding eligible P visit. P could have made at most one further issue then. Its first issue at visit 0 could not already be the same door again. This proves the claim, including the first entry when only T could have paid P.

P therefore needs three payments to reach A again. By visits 2 and 4 it can spend at most two further units in total from T. A can pay P no earlier than 3, and if it does so the trip has already finished before 4. A trip still running after 4 ends at 5, before P's next possible entry at 6. This proves separation in both door orientations. It also explains why the second source below matters.

## Why exactly 21?

Use the predecessor of the ready door until an actual last issue is available. At a trip boundary the three doors determine the next trip. There are 27 triples. A repeating sequence requires whole turns $t_A,t_B,t_C$ of the three doors. If it uses $m$ entries, balance of the three books gives

$$
3t_A=m+t_B,\qquad 3t_B=t_A+t_C,\qquad 3t_C=t_B.
$$

Thus $(t_A,t_B,t_C)=m(8,3,1)/21$. Every period is a multiple of 21. A deterministic map on 27 triples must therefore have just one cycle of length 21, with at most six steps to reach it. In a full period every reader pays through every door. At a cleared boundary two neighbours cannot each have paid the other last. Whichever payment arrived later would require the payee to issue again. This excludes three triples for A and B and another three for B and C. The exclusions are disjoint. Exactly 21 remain, so each occurs once.

This is the elementary path case of [rotor routing on directed graphs](https://arxiv.org/abs/0801.3306). The separation proof above lets the observers read that cycle under the actual batched service. Even ignoring payments from A, T pays P at least 200 times, P sends at least 66 back, and T therefore pays P at least 222 times. Hence P pays A at least 74 times. Starting at entry 28 leaves two full tours with actual prior issues and a closing mark at 70.

## What can A predict alone?

A sends eight payments to B per tour. For each, write 1 if B replies before the next P receipt, 0 otherwise. The two possible orders of B's other doors give rotations of **10100100** and **10010010**. These are rotations of each other. B sends three replies per nine payments, with one of the nine funded by C. That payment occurs in one of B's three complete turns, leaving intervals of two, three and three A payments to B. A pays B every third issue. Each reply arrives immediately after such an issue in A's book of receipts and issues. This gives the 6, 9, 9 gaps.

At an A payment to B there are eight possible preceding B,C pairs, excluding their mutual last payment. Follow each pair through the next B payment, advancing C only if visited. The resulting eight phases form a cycle. Its eight seven-bit histories are distinct. At six bits two phases still agree and forecast opposite replies. The [reader](check.py) constructs this table from door order alone for every orientation, checks the shorter ambiguity and predicts the full B and C trip from A's seven previous bits. It reads the other two books only for comparison. This bound refers to consecutive reply bits with unknown phase.

One station farther out, [P uses just twenty reply bits](ARMS.md) to predict 808 entire triples and trips. The same calculation recovers the distribution of phases from the sum of several equal-length arms.

## Which clock selects the entropy balance?

When A's last door points to B there are five compatible B,C readings. For each other door there are eight. A complete tour therefore gives A frequencies $(5,8,8)/21$. For interior A,B the three pairs with B pointing to C each admit two outside doors. The other five admissible pairs each admit three. Both comparisons use the same payments.

For any interior distribution $q$ on these readings, let $K_i$ count compatible exterior readings. Then

$$
H(q)+\sum_i q_i\log K_i=\log 21-D_{\rm KL}(q\Vert K/21).
$$

The measured frequencies uniquely maximize this sum on **each** cut. For A,B let $p$ be the fraction with B pointing to C, keeping equal weights within each group. At $p=6/21$ the two derivatives are $+\log(3/2)$ and $-\log(3/2)$. The conditional outside weights are uniform within each pair. These are finite record entropies.

There is a sharp clock test. Give a trip weight $h$ for its P entrance plus nonnegative fixed weights $u,v,w$ for each B-to-A, A-to-B and B-to-C receipt respectively. Assume positive total weight. If the preceding A door points to B, the next A door necessarily goes elsewhere. None of the three extra receipts occurs. The fraction of that group is therefore

$$
\frac{5h}{21h+3u+8v+3w}.
$$

Stationarity on the first cut requires $5/21$, forcing $u=v=w=0$. Counting all A credits gives **5/24** and fails. This selects the entrance count up to scale within the stated family if the entropy optimum is required. Requiring the optimum and then using this clock cannot independently verify that requirement. With P entrances specified beforehand the measured tour tests it directly.

This closes the frequency premise for these two finite cuts on this aperture. A universal ensemble, a correspondence with physical area at fixed proper volume and a prediction of motion or light from the same measured source remain open. The periodic reading has a finite fuel supply. Neither a particle rest energy nor a conversion to proper time has been measured.

[A test of any repeating detector](MEMORY.md) uses ten early lags or two later ones to exclude a stationary reversible model of the measured correlations.

## Acquisition and controls

The initial predictions were the uniform tour, the three receipt totals and the return gaps. The seven-bit test and clock comparison are deductions checked on the same books. Seeds 1477 and 2026, two inlet orders and three placements give 12 records per funding condition. Traversing each service in reverse gives identical books. Copies related by these checks are dependent.

* With 600 extra units at T, eight records contain 87 P entrances and four contain 88. On entrances 28 through 69 the 24 tours give **192 correct trip predictions**, including 72 numbered issues by C and 72 replies at A.
* With 120 at T, the records contain only 17 or 18 entrances. No full tour is available.
* With 600 at T and 300 at C, the minimum gap between B receipts on A's clock drops to one or two on every record. This breaks the single-source inference.

Run `python3 -IBS check.py` here to replay every book independently, verify the cycles for all 108 door arrangements and all 27 starting triples, and compare predictions. Run `python -IB acquire.py` with NumPy and the native compiler to regenerate the records in memory. The optional `--record` creates the archive only if absent.
