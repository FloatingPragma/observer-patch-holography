# From one combined purchase to a timing prediction

**Level-indexed repair v0.1 · 1, 2a and 2b · Complete Level 0.** The final law remains open. This is a finite implication of the [service rule](../../../../SPEC.md) and [measured calibration](README.md). The operators describe expenditures and delivered reports on this preparation.

## What balance determines

Every worker begins and ends the purchase with one resident unit. On the calibration each door of worker $u$ paid the same number $T_u$ of times. If $f$ is the deposited amount and $A$ the working adjacency matrix, balance gives

$$
 L T=f,\qquad L=3I-A.
$$

The [inverse calculation](inverse.py) assumes simple reciprocal contacts and at most three different working neighbours. Every remaining door goes to collection. For each label $u$ enumerate every subset of up to three other labels with turn sum $3T_u-f_u$. Remove a choice when some other label has no choice agreeing about their common contact, including its absence. Repeat simultaneously. No valid solution can lose a row. There were 14 single choices, then 33, then 38. The final choices agree pairwise, so this is a uniqueness proof in the specified class. The graph has 54 undirected working contacts and six collector doors. The hidden roster confirmed it.

On the connected graph let $r_u$ be working degree. The quadratic form of $L$ is the sum of $(x_u-x_v)^2$ over working edges plus $\sum_u(3-r_u)x_u^2$. A zero forces one constant, zero at collection. Thus $L$ is positive definite. The inference depends on the specified contacts and costs. Allowing arbitrary weights changes the inverse problem.

## Why the next purchases give whole turns

A linear solution alone might ask for fractions of a turn. In these purchases $t=L^{-1}f$ is a nonnegative integer vector. The following argument explains why each station really pays $3t_u$ times.

At the first clearance every worker has paid. Mark each worker's last paid door. A last payment to another worker must precede that worker's last issue. Each worker retains at least one unit, and receiving another unit requires a later issue before clearance. Thus the last doors have no working cycle.

Consider the proposed list of $3t_u$ issues at each station, starting from the actual ready door. It balances at every worker and returns each hand to its starting door. At a first attempted issue beyond a list, the payer has received at most the proposed total of incoming payments. It has at most its resident unit left, which forbids the issue. This argument also applies within a visit.

If settlement stops short, the unspent suffixes balance at every worker by subtraction. Summing shows no suffix pays a collector. The last proposed door of any unfinished worker must therefore point to another unfinished worker. But every such door was the last paid door before the purchase. A finite nonempty set would give a cycle. Hence there are no unspent suffixes. The same proof applies to the next purchase.

For the thin deposit of three everywhere write $t=L^{-1}3\mathbf1$. Uniform supply of twelve gives $4t$. For a deposit $g_u=3+p(3-r_u)$ the response is $t+p\mathbf1$ since $L\mathbf1$ counts collector doors. Receipts equal three times turns less the deposit. The inverse thus predicts a field of integrated expenditures. The clock calculation below uses the contacts and the current funding. No potential-dependent adjustment to the clock has been derived.

## How long complete service lasts

The graph has two sides. For this proof only, number the alternating exchanges from one at the first side's issue. No reader dates a signal by that number. A full visit gives a payment to each neighbour. To guarantee nine full visits everywhere whichever side starts, each worker needs at least $27-8r_u$ extra units. When it starts it can receive at most eight payments per neighbour before its ninth visit. This amount also suffices by induction on visits. Both uniform and compensated supply meet it. The latter uses 162 units against 456. The necessity concerns full service on either start, a stronger demand than any particular return.

At $p=6,7$ a degree-two worker on the starting side has $3+p$ units and two incoming payments after each visit. It issues three on each of the first $p+1$ visits and two thereafter through visit nine. All other workers remain full through nine. Here is a check that avoids assuming those incoming payments. Start each cumulative lower bound $I_u$ at zero. At an active visit replace it by

$$
 \min\left(I_u+3,\ g_u+\sum_{v\sim u}\lfloor I_v/3\rfloor\right).
$$

Every complete turn reaches every door, so the sum bounds actual incoming payments from below. Actual cumulative service obeys the corresponding minimum with actual receipts. Equality of the bound with three times the number of visits forces complete service throughout those visits. [The finite check](reach.py) evaluates both starting sides. The only losses of that certificate through nine occur at the specified workers, after visit $p+1$. Their neighbours are therefore full, giving the two incoming payments used above.

## What the two readers can predict

At $u$ mark receipt $j r_u$ for $j=1,2,3$. In the visits of interest there is at least one receipt per group and an intervening issue. Through the third group all incoming contacts pay. The mark is at exchange $n=2j$ if $u$ issues first and $n=2j-1$ otherwise. A mark cannot travel more than one edge per exchange. For distance $d$, reaching $v$ and hearing back require at least $d$ exchanges each way.

For each leg start with the reporting station. At the next exchange take the union of the neighbours of those current stations certified full at that exchange. Iterate $d$ times. The finite check finds the required recipient on both legs for every ordered pair and mark at $p=6,7,8$ and on uniform supply. Each forwarded payment carries the latest mark, so the first arrival at $v$ can return immediately on its next visit. No earlier report is possible.

This gives group $j+d$ at $u$ on return. The outward group at $v$ is $j+\lfloor(d+s)/2\rfloor$, where $s=1$ if $u$ issued first and zero otherwise. On uniform and compensated supply every relevant group at either station is full. At lower supply, work with the observed group boundaries. The sender's intervening issues total $3d$, less $\max(0,j+d-p-1)$ only if it is a degree-two worker on the starting side.

**Thin control.** The first guarantee needs full incoming contacts through the original mark, full sender service through the last issue preceding the proposed return and full paths both ways. That suffices for $3d$ issues. To guarantee the closing credit $(j+d)r_u$ as well, require all incoming contacts full through return. With three units each these tests cover 1,983 and 1,413 queries respectively for each start. The intersections over both starts contain 1,560 and 912. These are sufficient sets. We derived them after seeing the thin pulse. The comparison never treats a query outside either set as a necessary failure.
