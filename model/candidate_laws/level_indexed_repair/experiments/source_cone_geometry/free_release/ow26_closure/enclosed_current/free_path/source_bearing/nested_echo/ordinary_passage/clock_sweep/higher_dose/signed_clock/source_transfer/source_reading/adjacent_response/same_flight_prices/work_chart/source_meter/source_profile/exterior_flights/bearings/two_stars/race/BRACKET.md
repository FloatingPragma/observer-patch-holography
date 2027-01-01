# Can both returns keep the same delivery times?

**2a and 2b · [Pair 21](README.md), all three openings.** If 7 and
9 transfer two local durations unchanged across preparations and 18
reads equal time per successive receipt, **at least one round trip
changes its delivery time**. This holds even with a different tick
size in each preparation and arbitrary positive waits at each visit.
Equal credit spacing in elapsed time is a hypothesis to test.

## Four receipts at 18

Use the ordinary books, arm A after the payment at 33 and B after
the payment at 52. Follow 7's release and then 20's reference.
[Check the signed contacts](bracket.py) with `python3 -IBS bracket.py`.

| At 18 | 104 | 105 | 106 | 107 |
|---|---|---|---|---|
| Incoming in A | 7 | 9 | 35 | 9 |
| Incoming in B | 9 | 35 | 7 | 9 |
| Following issue in both | 35 | 9 | 7 | 35 |

* **J** runs from 7's issue of ticket 54 at credit 141 to its receipt
  from 18 at 142. **K** runs from 9's issue of ticket 26 at 76 to
  its receipt from 18 at 77. Each return closes on its sender.
* Translate these intervals additively into comparison units. Assume
  equal J across arms and equal K across arms. The full ordinary
  journals at 7 and 9 match including recorded grants. A reader
  based solely on these local prefixes with the same conversion
  would give these equalities. Other registrations reveal differences.
  The [earlier issue comparison](ORDER.md) and clock origins are unused.

Let $a,b,c$ be 18's consecutive receipt gaps starting at 104 in A
and $p,q,r$ the same gaps in B. Let $w_{A,i}$ be 18's wait from
receipt $i$ to the following issue, similarly in B. Each lies
strictly within its receipt gap. Let $F_7,F_9$ sum just the two
issue-to-receipt deliveries at the ends of each return. They include
any unobserved delay before a receipt. Intermediate excursions count
in the elapsed interval at 18.

$$
\begin{aligned}
J &= F_{7A}+a+b+w_{A,106} = F_{7B}+w_{B,106},\\
K &= F_{9A}+w_{A,105} = F_{9B}+p+w_{B,105}.
\end{aligned}
$$

For $O$ the gap between 18's issues after 105 and 106, subtraction
gives $\Delta F_7-\Delta F_9=a+p+q+O_A-O_B$ with changes B minus A.
Since $O_A>0$ and $O_B<q+r$, the difference exceeds $a+p-r$.
With regular ticks in B alone it exceeds **one A gap $a$**.

## How uneven must 18's clock be to preserve both totals?

If each $F$ transfers unchanged, then

$$
 b>w_{A,105}=p+w_{B,105}>p,\qquad
 r>w_{B,106}=a+b+w_{A,106}>a+b>a+p.
$$

Write $M$ for the larger of the two within-arm longest/shortest
receipt-gap ratios. Then $M\ge r/p>1+a/b\ge1+1/M$, so
**$M>(1+\sqrt5)/2$**. Independent constant gains at 18 leave both
ratios unchanged.

**One more interval at 9.** Also transfer the duration from receipt
77 to issue 79, adjoining K, and assume the change in delivery time
from ticket 26 to 27 on 9 → 18 agrees across arms. This includes
fixed directed prices. The issue separation plus that change equals
18's separation between the two arrivals, hence $b+c=p+q+r$.
Therefore $c>a+p+q$. Put $x=\min(a,b)$ and $y=\min(p,q)$.
Now $(M-1)x>2y$ and $My>2x$, forcing **$M>(1+\sqrt{17})/2$**.

## Sharp controls

With all delivery times one, the [replay](bracket.py) dates both
reconstructed routes from 7's launch through 20's reference. For
positive gaps with $b>p$ and $r>a+b$, scale until
$a,b-p,c,p,q,r-a-b$ are at least 300. Give each turn one unit except
for waits $p+1$ at A105 and $a+b+1$ at B106 and slack at 52 before
each of the first three visits to 18. Arrange first arrival after
$400+p+q$ or $400$ units from release, then the prescribed gaps.
52 can tell the arms apart by its grant. Launch the reference three
units before the final receipt, after clearance. These are existence
examples with a free reference launch, no elapsed-time constraint
before release and no global clock premise.

| Gaps in order, up to rounding | Verified $M$ at $n=10^9$ |
|---|---|
| $a=n(\sqrt5-1)/2, b=n+300, c=p=q=n, r=a+b+300$ | 1.618034589 |
| $a=b=n(1+\sqrt{17})/4, p=q=n, r=2a+300, c=a+2n+300$ | 2.561553112 |

As $n$ grows these approach the respective bounds. Both match J and
K. The second matches 9's extra interval too. The records alone
still admit fixed delivery with uneven receipt durations. Separating
travel from unrecorded delay requires another independent comparison.
