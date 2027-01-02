# How the right launch reaches D

**2a · OW-03 and OW-30.** Swap only the right launch, keeping the left
and middle launches fixed. With no right grant, D's book agrees through
all 40 recorded services in every pair. With the right grant the two
books differ, whether or not the left grant was given. There are 160
pairs per grant choice, including the repeat scans. The following is a
retrospective trace of the [simultaneous trials](../PLAN.md).

## The local reading

At the cut let $l,z,r$ say whether each reader heard its companion at
its primary intake, from left to right. Let $y$ be the middle supplier
B's last intake size minus one. On the records $m=1-z+y$ is the number
of middle launches. These inputs can be read without the launch labels.

Hold the left grant fixed. D counts incoming groups closed by its own
next payment. Adding the right grant gives this sequence through group
ten on **320 of 320** copies.

1. If $l=1$, start with 65277 alone.
2. Take $5-m-r$ groups with all three payers.
3. Alternate 65163 alone with the pair 65277 and 65255.

Without the right grant the initial rule holds and triples continue
through at least group seven. The funded rule eventually fails on all
32 complete Level 5 copies at the fourth appointment, first at groups
12 through 16. We use the following substitutions for Level 5.

| Level and ring | U | C | X | H | T | Y | B |
|---|---:|---:|---:|---:|---:|---:|---:|
| 202 left | 65266 | 65277 | **65252** | 65255 | 65250 | 65273 | 65278 |
| 202 middle | 65180 | 65183 | 65176 | 65165 | 65166 | 65163 | 65178 |
| 202 right | 64128 | 65153 | 64768 | 64775 | 64772 | 65155 | 65158 |
| 5 left | 1576 | 1641 | **1616** | 1623 | 1620 | 1643 | 1646 |
| 5 middle | 2034 | 2039 | 2036 | 1995 | 1998 | 1993 | 2032 |
| 5 right | 2018 | 2041 | 2028 | 2031 | 2026 | 2043 | 2046 |

## Why the first extra payment reaches the middle

The two grants go to left B and right X. At right B compare the intake
in service 4 and the one in service 8. The prior page leaves nothing
spendable. Each intake lets B pay one neighbour per receipt in the order
W, right C, right Y. W is 65157 or 2045. Only the triple reaches Y.

| Right bit | Right grant | Payers at 4 | Payers at 8 |
|---|---|---|---|
| 0 | No | W Y | W |
| 0 | Yes | W Y | W Y C |
| 1 | No | W | W Y |
| 1 | Yes | W Y C | W Y C |

Thus the first extra B → Y is at service 5 for $r=1$ or 9 for $r=0$.
Y pays middle X next. These service numbers align matched copies for
audit. They supply no elapsed time.

## Two comparisons of the route

Keep a transfer if it occurs in that service on the changed copy and is
absent on the control. Check sender and receiver, including payload. Trace
all walks using one such transfer in each consecutive service ending at
D's first change. A walk witnesses a chain of changed payments. It assigns
no identity to a unit and need not be the only causal explanation.

From right B the common route is

    right B → right Y → middle X → middle C → middle B → middle Y → D

Three possible excursions each add four transfers. Insert A at right B,
F at middle C and G at middle B.

| Excursion | Stations after insertion point, including return to the next part of the route |
|---|---|
| A | right C → U → C → B, all on the right |
| F | middle X → H → T → Y, then continue to middle B |
| G | middle C → U → C → B, all in the middle |

**Swap the sign, right grant present.** Compare $r=1$ to $r=0$. Start
with either right U or right B, then right C → U → C → B. From here use
the common route with F exactly for $z=1$ and G exactly for $y=0$.
Both walks reach D at service $18-4m$. This holds for either left grant
choice. Removing the right grant gives no difference at D.

**Add the right grant, left grant present.** Compare the same sign on
both copies. For $r=1$ start at right X in service 1. For $r=0$ start at
right X in service 3 and first go to right C and back. In either case
continue from right X through right H → T → Y → B. The recorded walks
then use precisely these choices on the common route.

| Middle | Excursions per walk |
|---|---|
| Blank | A and F, or F and G |
| Single, $z=r$ | A or F |
| Single, $z\ne r$ | A or G |
| Double | None |

All end with middle Y paying D alone at service $22-4(m+r)$.
The left-only copy has no entry at D in that service. Run
**python3 -IBS read.py** here to [check](read.py) both comparisons on
the [original archive](../pages.json.gz).
