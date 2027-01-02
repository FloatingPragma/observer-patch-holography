# Two local tests identify the original funding split

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers 19 and 40 can identify whether the whole purchase was funded at 3 and 10 by comparing **one interval each**. If so, 19 can later recover the net fraction spent by 3 in the original purchase. This identifies when the [original source hypothesis](POSITIVE_SOURCE.md) applies. The experiment does not establish its interpretation as gravitating energy.

[Finite replay](grant_pair.py) · [Original books](crossed.json.gz) · [Separate intervention plan](LOCAL_BILL_PLAN.md) · [Native interventions](local_bill.json.gz)

## The two readings

Use fresh copies after first clearance, command, shift and route zero, thresholds 113 and 118. Admit **one** batch of 1,040 units among $(3,10,8,23)$. Require that the original purchase without probes returns every payment hand to its opening door. The [crossed test](CROSSED.md) kept one such allocation for each of 1,327 endpoint pairs. Here all **90,907** eligible allocations count.

On the active copy, each endpoint receives three extra units immediately after the committed update containing its own first new receipt. Neither waits for the other. Count issues on that local book strictly between its first and second receipts. The observers can compare these integers later. No duration, peer timestamp or account of the funding enters either reading.

| Issues at 19 | Issues at 40 | Eligible allocations at either priority |
|---:|---:|---:|
| 3 | 3 | 90,125 |
| 3 | 4 | 512 |
| 4 | 3 | 259 |
| 4 | 4 | 11 |

**Both read four exactly when neither 8 nor 23 was funded.** Each alone can give a false positive. With zero, one or two extra units each observer always issues one, two or three times respectively. It can spend all those units at its next visit before another receipt is possible. Three extra units are the first test of whether the fourth payment fits.

## Why the pair is decisive

Write $L,R$ for receipts at 19 and 40 on the unprobed purchase. By the [turn balances](CROSSED.md#one-reading-per-observer), grants to 8 and 23 sum to
$$
 G_8+G_{23}=\tfrac{10}{3}(L+R)-1040.
$$
The two counts are multiples of three and $3L+R$ is divisible by eight. Thus $L+R$ is divisible by six and the displayed sum is a multiple of 20.

If 8 starts with at least three extra units, its first visit pays all three doors starting with 19. Observer 19's next visit issues three times, once back to 8. So 8 has funds and its next door pays 19 again. The second receipt closes the interval after just three issues. The same reasoning applies to 23 and 40. Two fours therefore require $G_8+G_{23}\le4$, forcing zero.

The remaining splits are $(104j,1040-104j,0,0)$ for $0\le j\le10$ by the [complete-turn divisor](CYCLES.md#why-104-works). The signed service replay gives two fours on all eleven. More generally 40 reads four exactly for $G_{23}\le1$. Observer 19 reads four for $G_8=0$ and three exceptions, $(2,98,1,939)$, $(0,480,2,558)$ and $(0,760,1,279)$.

**Exhaustion.** For each feasible $L,R$ use every integer in the [allowed interval](CROSSED_PLAN.md) for the turns at 3. The balances give a unique grant vector per point. Each vector really clears at the prescribed turns. No station can exceed its quota first since it must keep its last unit. If service halted short the remaining payments would have to stay inside the unfinished set, by subtracting balances at clearance. This is impossible since the last prescribed doors lead along $23\to38\to21\to8\to3\to10$ to collection and directly to collection from either end. This uses the stated opening.

## A prediction for 3's withheld book

At clearance the active counts are $L'=L+1$ and $R'=R+1$. To compute totals one may supply the six extra units at the start or stabilize the unprobed purchase first. The original issue order remains affordable with extra units present. Two legal terminating orders with the same funding have identical issue counts, since the first station to exceed the other order's final count cannot yet have received any extra payment. The scheduled probe order is legal with all six units present initially and ends after both deposits. On the returned hands three extra units at each end give one new receipt apiece. This argument preserves totals only.

After two fours, 19 obtains $j=(L'-97)/12$ and 40 obtains $j=(217-R')/12$. With $X=104j$, predict the unprobed fraction
$$
 (I_3-N_3)/I_3=104X/(60216+87X)
$$
where $I_3,N_3$ count issues and receipts on that original book. This matches all eleven withheld native fractions per priority. The test still needs the declared budget, eligible preparations and a clearance cut for the final count.

## Why this does not weigh one credit

Try $(420,580,40,0)$, $(500,500,20,20)$ and $(580,420,0,40)$. All have $L=R=162$ and $L'=R'=163$. The answers are $(3,4)$, $(3,3)$ and $(4,3)$. The order reverses while the [proposed energy per credit](CROSSED.md) at each station stays fixed across the three. The next receipt sets the deadline. A change in opportunities to spend need not mean a change in local work value. An independently calibrated energy assay and the conversion to gravitational strength remain open.

Run **python3 -IBS grant_pair.py**. It checks the no-probe signed prefixes against the original 1,327 purchases per priority, replays the [registered service](../../../SPEC.md#opening-and-service) through both answers on every eligible allocation, and checks the withheld fractions and controls. The 90,907 cases are finite calculations. The [separate acquisition](acquire_local_bill.py) includes 24 joint interventions per priority.
