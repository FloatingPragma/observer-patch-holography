# How much variation do two observers have to allow?

**2a and 2b · Both Level 202 placements of the [paired echo](../README.md).** P counts its own dispatches to F. Y counts its own receipts. They compare matching records through F. **Neither observer needs a steady rate.** Even if every payment has its own positive travel and waiting time, the records exclude some ways of making both sets of intervals regular.

Try giving each observer a longest interval at most **1.05 times its shortest**. This fits the first-early preparation and fails on first-late. With only the first of the three extra grants, perfectly regular intervals for both observers fit. These are existence and exclusion results across reconstructions. The observers record the same number of local steps whether or not a reconstruction assigns the steps equal durations.

## The exact test

Use VS at P 662994 and FS at P 1728332. Give P 56 after group 28. On the two-move copies, F gets 1, 7 and 1 units after its P receipts 65, 69, 82 or 66, 69, 81 respectively. The earlier [additive error test](README.md) selected the following ranges after inspecting the books. Retain them here.

* Write $U_j$ for P's jth dispatch to F, $28\le j\le94$. D can replace P throughout.
* Write $Y_m$ for Y's mth receipt, $22\le m\le70$.
* Consider any proposed dates that strictly respect every local order and every matched issue before receipt through settlement. Dates are a representation for testing a reconstruction. Only the observers' own clocks enter as records.

Within each list separately, divide the longest reconstructed gap between consecutive listed events by the shortest. Give those two ratios upper bounds $R_U,R_Y\ge1$. Their exact joint feasibility condition is

| Release | Condition on allowed ratios |
|---|---|
| First early | $R_U R_Y>99/91$ |
| First late | $R_U R_Y>481/435$ |

The lower bounds apply to each sender separately. Witnesses can meet the same cap for both senders at once. There is no requirement that the rate at Y equal either sending rate. A cap of 1.05 bounds the *ratio* and differs from allowing five percent to each side of a nominal rate. The square of 1.05 lies strictly between the two thresholds.

## Why the product is necessary

In the [replay](spread.py) all the following strict comparisons are paths through F, each checked by door and ordinal at both placements and for each sender.

| Release | Y span enclosing a sender span | Y span inside a sender span |
|---|---|---|
| First early | $Y_{22}<U_{30}<U_{63}<Y_{48}$ | $U_{68}<Y_{52}<Y_{64}<U_{82}$ |
| First late | $Y_{22}<U_{30}<U_{67}<Y_{51}$ | $U_{67}<Y_{51}<Y_{64}<U_{82}$ |

Let $u_-,u_+$ and $y_-,y_+$ be the shortest and longest gaps. The first early enclosure forces $26y_+>33u_-$. The second forces $12y_-<14u_+$. On first late the corresponding comparisons are $29y_+>37u_-$ and $13y_-<15u_+$. Thus $y_+/u_->c$ and $y_-/u_+<b$, with

$$
 (c,b)=(33/26,7/6)\quad\text{or}\quad(37/29,15/13).
$$

Dividing gives the strict product test. No chosen origins, common tick, delivery floor or equal flights enter the argument.

## Why the product suffices

First build a limiting representation allowing ties. For this construction only, put both senders' selected dispatches at $j$ and set

$$
 Y_m=\min\{30+c(m-22),\,82+b(m-64)\}.
$$

The gaps are between $b$ and $c$. The replay verifies this representation on the complete order at both placements. It uses [the extension check](read.py), advancing lower bounds along local and payment edges and checking every upper bound. The traversal order has no time significance. The replay also checks a strictly ordered representation with the same sender dates and unconstrained individual Y gaps, using the earlier additive bounds with an extra 1/84 of a sender period. Mix an arbitrarily small positive share of this strict solution into the limiting one. Now every edge is strict, both senders still have unit gaps and Y's extremes $l,h$ are arbitrarily close to $b,c$. In particular choose the share small enough that $h/l<R_U R_Y$.

The last step lets both sets of gaps vary. Let $f$ be the increasing piecewise linear function taking each of these Y dates to its own ordinal. Continue outside their range with slopes between $1/h$ and $1/l$. Apply the same remapping $t\mapsto t+k f(t)$ to every date, for $k\ge0$. This preserves every strict order. Each Y gap gains $k$. Each sender gap is between $1+k/h$ and $1+k/l$. Therefore the two ratios are at most

$$
 \frac{h+k}{l+k}\quad\text{at Y},\qquad
 \frac{1+k/l}{1+k/h}\quad\text{at either sender}.
$$

Their product is $h/l$. The first bound decreases continuously from $h/l$ to 1 while the second increases from 1 to $h/l$. Choose $k$ meeting both caps. If Y must be exactly regular use $f$ alone. This proves sufficiency including either endpoint. On the single-move controls the replay checks strict solutions with both sender dates $j$ and Y dates $4m/3-1/6$.

Run `python3 -IBS spread.py` here. The eight releases contain 120,134 matched deliveries. The result restricts every additive reconstruction on these histories. It does not identify which observer's intervals vary, a unique mapping between clocks, travel distances or a gravitational source.
