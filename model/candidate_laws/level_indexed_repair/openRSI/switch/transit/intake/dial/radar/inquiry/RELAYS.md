# What can a relay clock settle?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1486.** On [141 openings at two receipt priorities](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/README.md), two local round trips exclude constant time per signed entry, even allowing a different unit at each observer. On 40 of these 282 settings, a single comparison at observer 23 would decide which journey including waits takes longer. Even two exact durations there leave the link delay open. The [replay](relay.py) uses the [registered books](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/registered.json.gz) and their directed payment matches.

## Two readings on two clocks

Observer 23 sends to 40, who receives and sends back at its next working issue. Observer 23 records the return. Call the full interval at 23 $v$ and the interval between receipt and reply at 40 $q$. In any common duration units,

$$
v-q=d_{23\to40}+d_{40\to23}.
$$

Neither origin enters. Each $d$ runs from a signed issue to its matched signed receipt and can include processing. The equation needs only comparable durations for these two intervals. Interpreting the difference as twice a one-way flight time requires more.

Every setting contains all three exchanges below. A step is one advance along the local signed book, counting the final entry and excluding the starting entry.

| Sender | Steps out to return | Steps at the replying observer |
|---|---:|---:|
| 23 | 1 | 2 at 40 |
| 40 | 2 | at least 2 at 23 |
| 23 | 2 | 2 at 40 |

* If one step always cost $x>0$ at 23 and $y>0$ at 40, positive link times would give both $x>2y$ and $2y>2x$. These inequalities contradict each other even if the delays vary.
* In the first and third exchanges, 40 executes the **same** pair of issues (doors 1 and 2). At 23 the third exchange adds a door 1 issue before the same return symbol. If the sum of the link delays is stationary, assigning a positive duration to each symbol by observer and door also fails. It would add time at 23 with no change at 40 or on the links.

The [law’s receipt clock](../../../../../../../SPEC.md) advances on an incoming payment only. The 40 turnaround contains two issues and **zero new receipts**. The tests above concern the finer signed book. They preserve the receipt counts and exclude two ways of converting signed entries to elapsed duration. A modular clock with intervals depending on the history still requires its own calibration.

## A sharp interval on the full books

Use a family of comparisons. Space the working issues of 19 by $T$ and those of 40 by $T$ with relative origin $-T/2$. Assign a common delay $d$ to all matched payments in the eight books. Require strict local order and positive delay, leaving other gaps free per setting. These are hypotheses about the observers' comparisons. No scheduler date is measured.

**Every setting admits exactly $0<d<T/2$.** At each endpoint a working issue gets a causal reply before the next working issue, so $2d<T$. For sufficiency the replay assigns an unknown number to each issue and that number plus $d$ to its receipt. It verifies every adjacent inequality, match and working issue. At $T=1000$ it finds weak solutions at $d=0,500$ and a strict solution at $100$. Interpolating from the strict solution towards either boundary gives all interior values. The boundaries themselves are excluded.

### What an extra measurement at 23 buys

Use [word 4222](DISPATCHES.md#eight-registers-two-trips), identified by four earlier periods at 19. In the six-turn comparison let $J$ be the first report at 40, between its working issues $B_t,B_{t+1}$. Three **consecutive** entries at 23 are

| Entry at 23 | Contact |
|---|---|
| $C_-$ | Issue to 38 after receiving $B_t$ |
| $C$ | Issue to 40 that carries $J$ |
| $D$ | Receipt of $B_{t+1}$ |

Write $u=C-C_-$, $v=D-C$ and $q=B_{t+1}-J$ in comparable units. The exact feasible region in this family is

$$
d>0,\qquad u>0,\qquad v>2d,\qquad u+v<T.
$$

Indeed $q=v-2d>0$ and the two receipts from 40 are $T$ apart. For the converse, set $x=C_- - B_t$ and $y=C-B_t$. The region becomes $0<d<x<y<T-d$. In units of $T$, the replay verifies a weak extension to every signed event at each vertex $(d,x,y)$ of its closure,

$$
(0,0,0),\quad (0,0,1),\quad (0,1,1),\quad (1/2,1/2,1/2).
$$

Every interior point is a convex combination with a positive weight on a strict interior solution. To see this, subtract a sufficiently small weight of that solution and renormalize. The remaining point still lies in the closed region. Thus all local inequalities can be strict simultaneously.

Even fixing $u=v$ only narrows the range to $0<d<T/4$. Fix both intervals numerically and the exact remaining range is $0<d<v/2$. Here are two strict extensions checked on **each of 40 settings**. The two predictions use example units. The journals do not measure these durations.

| $T$ | $u$ | $v$ | Delay $d$ | Turnaround $q$ at 40 |
|---:|---:|---:|---:|---:|
| 1000 | 350 | 350 | 100 | 150 |
| 1000 | 350 | 350 | 150 | 50 |

An independent interval at 40 would distinguish them. It would determine the sum on this link. Transferring that calibration to other links requires a separate test.

## Which journey took longer?

Drop common delay, equal rates and fixed relative origin. Keep [regular working issues](DISPATCHES.md) with period 1 at 19 and $g$ at 40. Write them as $A_i,B_j$. On every 4222 setting, directed matches and local order give $A_k\prec B_{k+3}$ for some $1\le k\le3$ and $B_i\prec A_{i+2}$ for some $443\le i\le446$. Subtracting the two bounds on the origin gives

$$
g<\frac{i+2-k}{i-k-3}\le\frac{443}{438}.
$$

It suffices that **$u/v\ge5/438$** at 23. In fact $B_t\prec C_-\prec C\prec J\prec B_{t+1}\prec D$, so the fraction $b_6$ of 40's turn elapsed at $J$ exceeds $u/(u+v)\ge5/443$. Using the receipt fractions $a$ at 19 and $b$ at 40 from the dispatch comparison,

$$
L_6-L_4=2+a_6-a_4+g(b_6-b_4)>1-(438/443)g>0.
$$

The replay verifies equal steps at 23 are feasible even at $g=1.001$. Equal step **counts** do not prove the ratio. [Without the bound](phases.py), all three signs fit that same gain and origin.

## What actually traversed the ring?

Follow the last eligible issue on each leg to its first report. The replay enumerates the intervening matched transmissions, including possible detours. Each leg below has exactly one chain. The two arms from 19 to 40 are **L** via 8, 3, 10, 23 and **H** via 8, 21, 38, 23. Return arms run in reverse.

| Early word | $(X,Y)$ in the dispatch comparison | Out | Back |
|---|---|---|---|
| 4222 | (4,1) | L | H |
| 4222 | (6,1) | H | L |
| 2422 | (7,1) | L | L |
| 2422 | (6,2) | H | H |

For 4222, **stationary reciprocal link times cancel from the difference**, whatever the price of each link. Any remaining difference comes from service between receipt and reissue. Without reciprocity, shift every receipt on $8\to3$ by a quarter of one example unit in either direction. The replay verifies both signs of the link-time difference while preserving all entries at 19, 23 and 40. For 2422 even reciprocity permits both signs by shifting both directions of that link together. This coexists with a [strict order of the two durations including service](DISPATCHES.md).

Run `python3 -IBS relay.py` here. The comparison uses the eight signed journals, with no assumption of simultaneous intake or access to a repair schedule. The physical conversions, an independent source contrast and the response of a released probe remain open.

## Spacing every issue

Can one clock comparison work unchanged across different purchases? In the first family only **working** issues were regular. Now give all three issues in each turn at 19 and 40 a spacing $T/3$. Keep a common issue-to-receipt delay $d$ on every matched payment. Let $p$ be the lead of 40's working issue over the same ordinal at 19, so $A_i=iT$ and $B_i=iT-p$ after choosing an origin. All remaining placements can vary by book. We ask for **one** pair $(p,d)$ that works on the whole menu.

With equal thirds at both sponsors and a single delay on every link, the exact region common to the 282 original settings is

$$
d>0,\qquad 2T/3+d<p<T-d.
$$

In particular $d<T/6$. The half-turn lead fails as a common choice. At $T=3000$, $p=1500$ and $d=1$ the reader constructs strictly increasing dates with at least one unit of separation for 274 settings. The other eight fail that check. The two bounds use different preparations and do not constrain a fit allowed to reset the lead independently on each.

### How two sets of receipts give the bounds

With common delay, when two payments arrive in strict order their issue dates must be in the same order. Write $s_{a,b}$ for the issue from $a$ to $b$ identified by the matches below. Each comparison uses just the first contact of that directed pair unless specified.

* **Lower bound.** Start four units at 8, three at 38 and one at 3 with reversed receipt priority. Observer 23 receives from 40 before 38. Observer 38 issues to 23 before 21. Observer 21 receives from 38 before 8. Observer 8 issues to 21 before 19. Observer 19 receives that payment before its first issue. Consequently

$$
B_1<s_{38,23}<s_{38,21}<s_{8,21}<s_{8,19}<A_1-2T/3-d.
$$

* **Upper bound.** Start three units at 8, one each at 21, 23 and 10, two at 3, with ordinary priority. Observer 8 receives from 19 before its **second** issue to 3. Observer 3 receives that payment before the first from 10. Observer 10 issues to 3 before 23. Observer 23 receives from 10 before 40’s **second** working payment. Thus

$$
A_1+d<s^{(2)}_{8,3}<s_{10,3}<s_{10,23}<B_2.
$$

For sufficiency the [replay](spacing.py) checks all eight signed books at the three weak vertices $(p,d)=(2000,0),(3000,0),(2500,500)$ and a strict point $(2500,100)$ at $T=3000$. The same convex argument as above covers the open triangle. The numerical translation in the replay simply keeps the search variables positive.

### Transfer and an unresolved reading

We fixed this region on the original books before testing it on two additional menus. The three vertices and strict point extend to **all 512 [paired drives](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/lattice/README.md)** and **all 162 [donated preparations](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/README.md)**. Use only the sponsored part after the two formation payments for the donated comparison. This checks compatibility with the added records. It makes no claim that those menus alone force both bounds.

On each original 4222 setting fix $T=3000,p=2500,u=600,v=1650$. Even with every issue time at both endpoints fixed, $d=100$ and $d=200$ both extend strictly. Observer 40's turnaround $q$ would be **1450 or 1250**, respectively. The two hypotheses disagree about an interval inside 40's turn, despite agreeing on every issue at both sponsors and on both calibrated gaps at 23. An independent reading of that interval would distinguish them.

Run `python3 -IBS spacing.py` here. The witness uses signed order, directed matches and the stated clock assumptions only. The common delay remains a proposed conversion and includes any processing before a receipt is recorded.
