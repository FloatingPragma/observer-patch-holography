# Can 40 tell when 23 waited longer?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** One comparison at 40 would prove an increase in 23's wait, given equal outbound delays on two sends. The signed books already say which intervals to compare. They leave the duration comparison open.

[Preparation](SPANS.md) · [Work panels](THRESHOLD.md) · [Six intake orders](../../../../../../../relay_work/SPANS.md) · [Issue gaps](INTERRUPTION.md) · [Exact replay](waits.py)

## One shared return

Count signed entries from one. Follow each issue from 40 to 23 through **the next issue back to 40**. This convention can give two sends the same return. Let $W_j$ be the interval at 23 from receiving send $j$ to issuing that return. The original 634 preparations give 359 distinct sets of eight signed books. The [additional panel](OUTGOING.md) brings the totals to 778 preparations and 503 distinct sets. There are six different pairs of opening words through entries 8 at 23 and 11 at 40, one per intake order. All give the following matches.

| Send | Issue at 40 | Receipt at 23 | Return issue at 23 | Receipt at 40 |
|---|---:|---:|---:|---:|
| 1 | 2 | 1 | 2 | 4 |
| 2 | 6 | 3 | 8 | 11 |
| 3 | 9 | 5 or 6 | 8 | 11 |

The third arrival is entry 6 when 10 precedes 40 in 23's intake order and 5 otherwise. The second wait strictly contains the third. **That sign needs only order.**

## Predict a difference across distinct returns

Let $X=[6,9]_{40}$ and $Y=[2,4]_{40}$ denote elapsed intervals in a proposed calibration. Require strict dates and comparable durations. If sends 2 and 3 take equal time from issue to entry, $W_2-W_3=X$. Write $D_1>0$ for the sum of the two transfer durations for send 1, including any intake delays. Since $Y=W_1+D_1$,

$$
W_2-W_1=X-Y+D_1+W_3>X-Y.
$$

Thus **$X\ge Y$ forces $W_2>W_1$**. No reverse delay has to repeat. Equal spacing of 40's issues would suffice because $X$ spans three issue gaps and $Y$ fits inside two. In fact $X$ contains no receipt tick at 40. The comparison requires a calibration of intervals between signed entries. Counting receipts cannot supply it.

**A test for changing transfer time.** Allow sends 2 and 3 different outbound delays $d_2,d_3$. Then $W_2-W_3=X+d_3-d_2$. If 40 finds $X\ge Y$ and 23 finds $W_2\le W_1$, together they prove $d_2-d_3>X-Y\ge0$. The sign test uses two within-observer comparisons. Each clock must keep the same gain over its own two intervals. Both duration measurements remain open. A common unit is needed to quote the size of the change. An observed change could include intake waiting.

The bound is sharp with unknown fixed positive directional delays on this direct link and only order on the other links. Fix any $X,Y>0$. Choose the sum $0<D<Y$, split it into two positive delays and set $W_1=Y-D$. Place send 2 after the first return, then send 3 after $X$. Give the third arrival any positive wait to the shared return. Hence $D+W_3$ can be any positive value. For $X<Y$ all three signs fit. To extend the construction, read only the direct contacts on both books. The two sequences coincide, begin with a send and never contain consecutive returns. Place each later send after the preceding contact has finished, giving any ensuing return a positive wait. Insert intervening entries in order. All paths to the other six workers from 40 pass through 23, so any detour between fixed entries adds only order already respected at 23.

## Even identical delays on all eight books allow opposite answers

Use the following illustrative dates with $\delta=-1,0,1$. Each of 40 and 23 needs only its local prefix and installed intake priority. Count $h$ from zero, independently at each observer.

* At 40, triple $h$ has issues 1, 2, 0 at $60h-20,60h,60h+20$. A return following this triple is at $60h+30+\delta(-1)^h$.
* At 23, group $h$ begins with a run of receipts. Slot $s$ enters at $60h+10+s-\operatorname{slot}(40)$. In the following run of issues let $f$ be the first door and $k$ the issue index from zero. Its date is $60h+20+\delta(-1)^h+k-((-f)\bmod 3)$.

The [relay checker](../relay.py) finds dates for the other six books separately per history. Every matched issue to receipt takes **10**, including the links away from 23 and 40. All successive entries increase strictly. These are feasibility witnesses in arbitrary units.

* With uniformly spaced issues at 40 the returns to sends 6 and 7 occupy entries 19–21 and 23–25 there. Their waits at 23 are $10-\delta$ and $10+\delta$. The signs can still go either way if the two collector issues are moved to $60h\pm1$. That makes consecutive issue gaps 12 and 20 cost one at both observers, leaving all direct contacts fixed.
* Starting from the uniform version, shift just the first triple at 40 and entry 1 at 23 by $\delta-60$. Now $X=60$, $Y=90$ and $W_2-W_1=\delta$. Even the same two interval readings and all the same transfer durations permit either sign or a tie.
* To trigger the change test, take this shifted version at $\delta=-1$. Change only the dates of entries 5, 6, 9 at 40 to 30, 31, 122 in the displayed convention. Now $X=91>90=Y$ and $W_2-W_1=-1$. The checker verifies the two outbound delays 39 and 8, with every other transfer still 10. This is a constructed positive control.

On the [six-unit example](spans.json.gz) with $(n,a,b)=(0,2,4)$ the later sends 13 and 14 give $[37,39]_{23}=10+\delta$ and $[41,44]_{23}=10-\delta$ in the uniform version. Sends 15 and 16 instead share the return 23:51 to 40:57. Their wait difference is $[45,49]_{23}$, equal to $[52,55]_{40}$ whenever these two outbound delays agree.

Run `python3 -IBS waits.py` here. The replay combines 466 distinct grant settings from the work and span archives, including all 378 higher doses, with the separate 168 intake-order trials. These give 108,808 sends and 55,244 returns. Including the 144 additional trials gives 131,848 sends and 66,908 returns. The controls constrain what can be inferred from these records. Physical travel times and the conversion of signed intervals to elapsed time remain open.
