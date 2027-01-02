# Why does only one reader notice the other grant?

**2a · OW-03 and OW-30 · Retrospective.** When both suppliers are funded,
the first change at U requires **two extra arrivals together** at its
companion C. In the reverse direction a response reaches the other
companion in every case. It pays the supplier back. Its reader sees
nothing change through ten intakes.

Use all 512 [appointments](../PLAN.md). Compare the free continuations
on copies that differ by one grant. Count intakes after the cut by the
reader's own intervening then primary payments. On bounded Level 202
U is 65180 and the right reader is 64128. The complete Level 5 test
uses 2034 and 2018. Below, numbers denote the Level 202 stations.

## The first change with both grants

Compare left alone to both. A right payment difference travels along

    65158 → 65155 → 65176 → 65183
    right B          X       C

A second difference returns by

    65183 → 65178 → 65173 → 65178 → 65183
      C     left B    W     left B    C

At each even intake of U through its first changed reading, inspect C's
previous intake. On the left-only copy it hears U alone. On both it
hears U and possibly X and left B. C has one resident, spends one unit
per arrival and starts at the door to X. The checked cyclic order gives
the following exact response.

| Extra payers at C | C pays in order | Comparisons |
|---|---|---:|
| Neither | X | 448 |
| X | X, left B | 640 |
| Left B | X, left B | 64 |
| Both | X, left B, U | 512 |

Thus U hears C alongside its primary payer P precisely at the first
coincidence. Either single arrival would fail. Each extra contact on
both routes is checked at both ends against its absence in the other
copy at the corresponding service.

Here is a forecast of that coincidence using readings available at the
cut. Let $z$ be U's companion bit there and $y$ left B's spendable
credits less one. Use $z_R,y_R$ on the right. At U's even marks 2, 4,
6, 8 predict the following presence bits through the first coincidence.

* From X use $(y_R,1-z_R,1,1)$.
* From left B use $(0,a,a\lor(1-z_R),1)$ with $a=y_R(1-z)$.

All matched. The first coincidence was at mark $m=4,6,8$ in 64, 256,
192 appointments respectively. On the joint copy **both clock payers**
appear at $m+3$ if reached. Every subsequent intake through ten has
the opposite clock payer to the original assignment. Those shifts
account for all 768 off-pattern readings.

## The two controls

**No left grant.** The right grant alone changes U first at marks
3, 5, 7 or 9 in 64, 160, 96 or 64 comparisons respectively. To predict
the first hit, index the X sequence above from $j=0$. Start with the
measured $(z,y)$ and replace it with $(1-y,1-z)$ after each index.
For each present X bit propose the following arrival and take the earliest.
Each route starts with the right B → C path above, beginning on right B’s
first service after the appointment plus $4j$ half-services.

* With $(1,1)$ the short route after C is left B → C → U, arriving
  at $2j+3$.
* With $y=0$ the route continues from C through X → 65165 → 65166 →
  65163 → left B → C → U, arriving at $2j+5$.
* With $(0,1)$ neither. In these 128 cases the difference reaches C
  and left B. Left B's payments to C remain unchanged.

**Reverse direction.** Adding only the left grant leaves right B's
contact sequence unchanged. Adding it when right B is funded sends
a difference immediately after mark $m$ along U → P (65157) → right B
→ 65153 → right B. Station 65153 pays the extra unit back. Its payments
to the right reader stay unchanged. Comparing its intake exposes a
response the right reader alone misses.

Run `python3 -IBS read.py` here. The [checker](read.py) traces every
winning route on the [signed contacts](../accounts.json.gz). Service
boundaries audit the routes, without assigning elapsed time. The routes
describe changed payments across matched trials. They do not tag a
particular credit or establish uniqueness of the causal path. The
short formulas for arrival bits summarize this tested window. Only
the response at C follows directly from its local balance and door order.
