# Can two identical pulses give the measured reversal?

**2a · Level-indexed repair v0.1.** A useful test for a phase would leave two alternatives equally likely after one pulse, then let a relative sign decide which alternative returns after the next. The [reversal experiment](../README.md) gives six pairs of observed alternatives. One unit at F changes P's answer in exactly half the openings, but **every opening leaves its original pair**. On this apparatus, no redistribution of a fixed number of units between F and Y can give both alternatives within a given pair from the same input on the steady cuts below.

## How the observers identify a pair

Keep the [24 openings per placement](../PLAN.md). At the first placement use P 662994 and H 662999, at the second P 1728332 and H 1728345. P counts intakes from H, H counts receipts from P and F counts receipts from P. Use contacts 48, 56 and 64. The three saturated donors P, H and D keep the direct payments matched. Each group delivers two external units to F. The only other input to F comes back from Y, which receives only from F.

* P records $B=1$ if F pays P. H keeps Y registered and records $C=1$ when the latest Y number stays unchanged. The last **three** matched $(B,C)$ readings identify the [position $a$](../../../../wheel.py) modulo eight on each steady cycle.
* F subtracts receipts from issues over its last eight groups to obtain $e$. Write $k=3-e$. The slot $r$ of the next missing F payment to P is zero for a miss now, or one to three for a later miss. On the cycle the previous four groups predict it. Equivalently, advance $a$ in steps of two until B is zero.
* The twelve occupied inputs have $k\in\{1,2,3\}$, with $k=4-r$ whenever $r>0$. Define the pair label $\lambda$ by the parity of $a$ and the number $r$ for $r>0$ or $k$ for $r=0$. Count an output outside the twelve as leaving its pair.

Each $\lambda$ has exactly one low and one high B answer. They have the same parity and complementary labels $k,4-k$. The [command](../acquire.py) exchanges them. The comparison uses the recorded pair, leaving the rest of each notebook available for further tests.

## A budget test

Assume the two endpoints, eight groups apart, are on the steady cycle with F's excess spent. Keep the external supply, doors and observer registrations fixed. Let $f,y$ be grants made to F,Y over this interval, with total $T=f+y$. F's book gives $e'=f$ by accounting, so $k'=3-f$. The [branch balance](../../../../../../../COUNTS.md#phase-response) gives

$$a'-a=16+f+3y=3T-6+2k'\pmod 8.$$

The ordinary sixteen units vanish modulo eight. Position $a$ labels the group producing the observed payment. The balance immediately after that group is $a+2$ on the cycle, so the offsets cancel. The identity allows feedback, multiple grants and arbitrary timing within the interval provided the stated endpoint and supply conditions hold.

For the **same pair** there are only two possibilities.

| Answer at the second cut | Change of position modulo eight | Required $T$ modulo eight |
|---|---:|---:|
| Reversed | $2k'$ | $2$ |
| Unchanged | $0$ and $k'=k$ | $2+2k$ |

For a miss now, the other member misses $k$ groups later, giving a shift $-2k=2k'$ modulo eight. For a high answer the shift to a miss now is $2r=2k'$. The unchanged case requires a total congruent to 4, 6 or 0. Thus **the total grant alone separates the two possible outcomes** if the pair survives. This restriction holds even for a randomized controller with earlier memory. Varying the total can signal the answer. Changing the drive, coupling another branch or reading during a transient would need a new test.

**A different drive.** If the readouts still identify steady endpoints and F totals issues and receipts over the entire interval, replace 16 by the number $N$ of actual payments from P and D to F. The same accounting predicts $N+3T-6$ modulo eight to be zero for a flip within the pair and $-2k$ for the unchanged member. P and D can check the input count against F. An extra turn at P could therefore disclose the answer through the drive. The four controls below use only $N=16$.

## All four controls

The [reader](check.py) counts every opening on the [original books](../books.json.gz). These are exact counts from 48 to 56, the same at each placement.

| Action | Same pair, unchanged B | Same pair, reversed B | Left pair, unchanged B | Left pair, reversed B |
|---|---:|---:|---:|---:|
| Idle | 8 | 0 | 16 | 0 |
| One at F | 0 | 0 | 12 | 12 |
| Two split by the command | 0 | 24 | 0 | 0 |
| Two each at F and Y | 8 | 0 | 16 | 0 |

Idle keeps the pair for $k=3$, and two at each station keeps it for $k=1$. After the four-unit grant, the older four-reading decoder fails on three openings per placement because its first reading still reflects the transient. The three-reading decoder was selected retrospectively. It separates all eight steady positions at each placement. An independent branch calculation checks that each decoded endpoint has returned to that cycle. For other programs, matching three readings alone does not certify this condition.

Run `python3 -IBS check.py` here to check the archive digest, all positions, both eight-group intervals and the budget residues. The [full payment replay](../read.py) checks the acquisition.

## What would distinguish a coherent pulse?

Write $X$ for the measured exchange on each pair. In a proposed two-level description, $R=(I-iX)/\sqrt2$ gives equal probabilities for B from either input, and $R^2=-iX$ reverses B. Insert a relative sign $Z=\operatorname{diag}(1,-1)$ between pulses and $RZR=Z$ restores B. The sign leaves the intermediate populations fixed. This is a conditional prediction requiring a coherent preparation, independent phase operation and readout calibration. A retained record distinguishing the alternatives can destroy this interference. Test the first pulse on separate copies and check the complete earlier histories, grants and registrations.

Even without a fixed budget there is a sharp classical control. Suppose the same stochastic rule acts twice and the twelve readings suffice for its next transition. Within one pair write $u,v$ for the probabilities to switch from low to high and high to low. If each step stays within the pair and the two inputs are equally weighted, the probability of ending at the original partner after two steps is

$$\tfrac12(u+v)(2-u-v)\le\tfrac12.$$

With the observed one low to three high openings per pair the expression is $(u+3v)(2-u-v)/4\le 3/4$. Both bounds are attained by $u=0,v=1$. If the pair can change, still count only paths ending at the original partner. Add the first-step probability of leaving the pair to each bound, using the corresponding input weights. Indeed paths staying in the pair contribute at most the displayed expressions since missing row probabilities can be added to the diagonal. A deterministic square root on the twelve labels must leave the pair on **every** input. It commutes with its square $X$, so sending any input to itself or to its partner would return that input after two steps.

These last bounds require the second operation to depend only on the current label, with the same transition probabilities as the first. A controller keeping the earlier answer or counting pulses can violate them classically. No coherent half pulse or independent sign operation has been established here.
