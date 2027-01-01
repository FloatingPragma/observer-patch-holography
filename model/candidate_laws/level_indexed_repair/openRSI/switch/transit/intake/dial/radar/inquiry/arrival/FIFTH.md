# One payment, one extra tick

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.**
Observer 21 sends a payment. Its entire signed causal past agrees in
two trials. The same budget reaches observer 38. Moving one grant
across a collector payment changes when 38 records the signal by **one
tick**. Reversing 38's intake priority removes the change.

[Books, reports and bills](fifth.json.gz) · [Native acquisition](fifth_native.py)
· [Independent replay and timing checks](fifth.py) · [Earlier test](EIGHTH.md)

## Ask the three observers

Use the [same eight workers](PING.md), 40 first, only 38 empty.
Give 38 four units after entry 9. After entry 22 it has ten receipts.
Its next issue pays collector 42. Give the fifth unit just **before**
that issue (early) or just **after** it (late). Both choices use
ordinary service and the same receipt count at the grant.

Read the table with 23 first in 38's intake order. Count entries and
receipts from one. The bill buys six jobs on a separate copy after
entry 22, including the early grant when present.

| Comparison | Early | Late |
|---|---:|---:|
| Further units needed by 38 for six jobs | 4 | 5 |
| Receipts at 23 through its entry 45 | 24 | 23 |
| Latest credit of 38 reported there | 10 | 9 |
| Receipt at 38 paid by 21's entry 16 | 9 | 9 |
| Receipt at 38 paid by 21's entry 22 | **12** | **11** |
| Receipt at 38 paid by 21's entry 28 | 15 | 15 |

Either the bill or the reading at 23 predicts the middle payment's
receipt number, given the priority. The books can be compared later.

**What causes the extra tick?** Entry 21 at 38 pays observer 21,
which records the payment at entry 17 or 18. Its reply at entry 22
carries credit 11. Following every earlier ticket recursively reaches
only through entry 21 at 38. Both fifth grants lie outside that past.
Even the earlier funding there agrees. The [older test](EIGHTH.md)
allowed different grants within the past.

* Early, 38 can pay 23 immediately after collection. Entry 24 reaches
  23 at entry 43, 44 or 45. The reply at 23's entry 48 and 21's payment
  enter the same intake at 38. With 23 first, these take ticks 11 and
  12 in that order.
* Late, collection uses the last spendable unit on that visit.
  At tick 11 only 21's payment enters. Two issues at 38 precede
  the next receipt.

Give 21 priority instead. Its three payments in the table enter on
**8, 11, 14** in both trials. Counting runs of adjacent receipts gives
a different control. At either priority the payments land in runs
6, 8, 10 early and 6, 8, 11 late. Grouping entries moves the discrepancy
to the following payment.

## A delay bound from three tickets

Keep 23 first. Shift the decision later by $n$ repeated blocks.
Put $s=6+3n$. Use issues $A,B,C$ of 21 at entries $4,16+6n,22+6n$.
Their receipts at 38 are numbered $3,3+s,3+s+g$ with $g=3$ early
and $g=2$ late.

Assume the last fraction $x=[B,C]_{21}/[A,C]_{21}$ of the sender's
elapsed span repeats on this identical prefix. Use compatible interval
units within each trial. Origins and positive unit factors may differ
between trials. Write $D_i$ for issue to booking, including handling,
$L$ for the elapsed span of the three receipts, and $G$ for the
last receipt interval. Subtracting successive dates gives

$$
 G-xL=xD_A-D_B+(1-x)D_C,\qquad
 |G-xL|\le \max D_i-\min D_i .
$$

Even for irregular ticks, the difference between the measured
fractions $G/L$ and $x$ bounds the delay range from below as a
fraction of $L$. With errors, use the minimum distance between
the allowed intervals. These comparisons need no synchronization.

**Test evenly spaced receipts at 38.** In units of one such period
in each trial, $G=g$ and $L=s+g$. The larger of the two delay ranges
must be at least

$$
 \min_x\max\{|3-x(s+3)|,\;|2-x(s+2)|\}=\frac{s}{2s+5}.
$$

The two signed residuals are equal and opposite at $x=5/(2s+5)$.
Moving either way increases one absolute residual.

| Shift $n$ | 0 | 2 | 17 | 100 |
|---|---:|---:|---:|---:|
| Sharp lower bound in receipt periods | 6/17 | 12/29 | 57/119 | 306/617 |

If flight time repeats on this link, handling must account for at
least that much variation in one trial. With the stronger premise
that the same elapsed intervals on the sender's prefix span the same
number of receiver periods, $D_C-D_B$ changes by one period. The
sharp minimum for the larger within-trial range rises to **1/2**.
If the interval from the receipt of $B$ to the issue of $C$ also
repeats in receiver periods, $D_C$ itself is one period longer early.
These events are causally ordered through 38's payment to 21.

## How sharp, and what remains free?

The checker gives explicit dates in example units on **every** signed
entry. A ticket and a successive local entry each impose strict
precedence. Merge the specified equal prefixes across a pair. Clear
denominators, leave more space between distinct locked dates than
there are entries, and propagate the lower bounds in causal order.
Verify each edge and each locked date separately.

* **Ratio alone.** Put $U=2s+5$. In sender units place issues
  $4+6j$ at $3j$ through $B$, and $C$ at $U/2$. Give each sender
  unit $(U+1)/U$ receiver periods early and $(U-1)/U$ late. Set
  $D_A$ to $(s+1)/U$ early and $1/U$ late. Then $D_C=D_A$ and
  $D_B$ takes the other value. Even the sender's entire prefix
  through $C$ can agree in its own units.
* **Same scale.** Use four units per receipt. Give deliveries from
  21 to 38 three units each except $C$, which takes five early
  and one late. This attains the half-period bound.
* **Regular ticks.** Give every delivery from 21 to 38 one unit
  except $C$ early, which takes five. One extra period of waiting
  suffices. Fixed positive travel is possible by taking a common
  duration below the shortest transfer and assigning the rest
  to handling.
* **Regular delivery on that link.** Give every such delivery one
  unit. Early, split the period after receipt $10+3n$ into two
  intervals of two units, then give the following interval eight
  units to regain the earlier schedule. Late, keep four throughout.

The last three examples keep identical dates on matching signed
prefixes at every home, including the local grant record at 38.
Transfers on the other links are free and positive. With 21 first
both of the last two controls use ordinary four-unit spacing and
one-unit delivery. These are fits to finite records. A separate
duration reading across the two competing receipts at 38 would
distinguish the two example fits. The operational tick change alone
does not establish a gravitational delay.

## Reproduction

Take all six priorities at 23, both at 21 and 38, both grant choices
and the four shifts above. Register 38 with 21 and separately with
23 on copies. The 192 settings give 96 pairs, 48 with 23 first.
Both registrations agree on all eight books and the bill. The two
kernel traversals agree. Each sponsor gets $3(22+4n)$ grants. The
table uses $n=0$. For later tests add $6n$ to the local entries in
the table at 21 and 38, $12n$ to those at 23, $3n$ to credit counts
at 38 and 21, and $6n$ to those at 23. The comparison using $A$
always keeps 21's **first** payment to 38.

The [repeated opening](../../../../../../../relay_work/span_check.py)
returns after eight more half-services to the same hands and
nonsponsor balances after the first sixteen. Each sponsor can pay
its full triples throughout the window. The block adds three
receipts and three issues at each of 21 and 38, and six of each
at 23. The replay checks that each such extra block adds one
21-to-38 contact in the regular part. This uses service order
only to verify the calculation. Each observer reads its own book.
The sharp fits above are checked on the four stated shifts.

Run `python3 -IBS fifth.py` here. With model dependencies run
`python3 -IB fifth_native.py` to replay the native acquisitions.
