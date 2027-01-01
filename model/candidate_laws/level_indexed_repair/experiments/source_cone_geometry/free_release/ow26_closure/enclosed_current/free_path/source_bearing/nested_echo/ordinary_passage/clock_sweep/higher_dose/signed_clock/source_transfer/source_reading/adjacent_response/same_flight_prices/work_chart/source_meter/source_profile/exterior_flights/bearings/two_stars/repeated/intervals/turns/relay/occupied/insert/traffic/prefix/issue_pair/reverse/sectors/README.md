# Can the registered hand run at one rate on the seven calendars?

**2b · Bounded Level 202 · q97.** Observer 29 can rule out one proposed clock conversion on each of 70 records. Give every incoming door a fixed slot and assume the installed hand advances uniformly in those calendar units. Even allowing any whole revolutions between receipts, at least one predicted sector advance misses by **$8/39$ of a revolution**. At observer 7 the sector alone admits different calendars. The full credit count rules out an exact constant rate there too.

[The two calendar choices](../INTERVAL.md) · [Local schedules](../ADJUST.md) · [Receipt comparison and exact bounds](read.py) · [Clock weights and overlap test](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/calibration/modular/JOINT.md)

[Can the reports from 54 supply a second phase at 7?](MARKS.md)

## Keep the same events

Use the [62 earlier histories](../../RECEIVER.md) on the two short sources and the [eight U57 interventions](../../../loop_work/README.md). After funding 52 at U51 and 54 at U52, give 14 and 48 one unit each at U57 or independently postpone either grant until after U58. U counts closing receipts from 33 at 16. Keep 72 intakes per observer per list, groups $-1$ to 70 at 7 and 0 to 71 at 29. These histories share prefixes. No probabilities are inferred from their multiplicities.

Record successive **actual receipts** on each local book, including the last of an intake and the first of the next. The [installed hand](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../RULE.md) advances one credit, or a third of a revolution, between these events. For the proposed slot dates at [zero shift](../vary.py) the counts are

| Observer | Gap 1 | Gap 10 | Gap 11 | Gap 12 |
|---|---|---|---|---|
| 7 | 10,080 | 4,970 | 0 | 0 |
| 29 | 7,288 | 2,814 | 1,528 | 628 |

Observer 7 receives from 0, 16 and 18 in that order on all 5,040 intakes. Moving the arrival from 16 by $d$ changes the two internal gaps to $1+d$ and $1-d$. The gap across intakes remains ten. At 29 missing payments leave empty slots. All four gaps occur on **every list**. Moving the arrival at 7 leaves them unchanged.

## The first obstruction at 29

If one modular evolution on a common hand advances the same three cyclic position projections by one sector at gaps one and ten, the group law makes gap eleven advance them by two. Observer 29 counts one credit in all three cases. This argument assumes each gap acts on the whole hand by the designated shift. A history-dependent response on the single position reached need not have that property.

For the installed rotation we can quantify the discrepancy. Give 29 an arbitrary rate $r$ in revolutions per calendar unit. Compare each advance with one third modulo one. A complete turn at any gap is invisible to this test.

$$E(r)=\max_{a\in\{1,10,11,12\}}\operatorname{dist}(ar-1/3,\mathbb Z).$$

Reduce $r$ modulo one. If $E\le8/39$, the four residues must all lie in $[5/39,21/39]$. From ten to eleven and from eleven to twelve a wrap would drop at least $18/39$, more than the width of this interval. Hence $2r\le16/39$. Now $10r$ lies between $50/39$ and $80/39$, so the residue condition forces its integer part to be one. The integer part of $12r$ is the same. Thus $12r\le60/39$, forcing $r=5/39$. The four absolute errors are $(8,2,3,8)/39$. The bound is sharp. This is an error per **interval**. If only endpoint phases have errors, at least one must miss by $4/39$ or more.

## What the sector leaves open at 7

We apply Emad Mostaque’s [criterion for an answer fixed by records](https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/proof/Edition/RelationalMethod.lean#L11-L96) to the rate and shift together. Keep every $0\le d\le1-\tau$ allowed by [the order comparison](../INTERVAL.md), with $\tau=1/1536$. The interval test at 7 alone has at least two exact answers when the winding is hidden.

| Shift $d$ | Rate $r$ | Revolutions across the three gaps in order |
|---|---|---|
| 0 | $1/3$ | $1/3,1/3,10/3$ |
| $3/5$ | $5/6$ | $4/3,1/3,25/3$ |

At the far endpoint $d=1-\tau$ the longer internal gap is 3,071 times the shorter one. If each advance is within $\epsilon$ of a third modulo one, then $3072\epsilon\ge\operatorname{dist}(3070/3,\mathbb Z)=1/3$. The smallest possible worst error is **$1/9216$** of a revolution. The rate $3071/6$ gives signed errors $+1/9216,-1/9216,0$ on the three gaps. A high rate can come very close on the sectors while missing many revolutions.

## Retain the winding

Let $a$ and $b$ be the least and greatest gaps at one observer. At constant rate $v$ in **credits** per unit, the smallest possible maximum of $|vg-1|$ over the gaps $g$ is $(b-a)/(b+a)$. The two extreme deviations balance at $v=2/(a+b)$. At 7 this error is $(9+d)/(11-d)\ge9/11$ credit. At 29 it is $11/13$ credit. The tests allow each observer a separate rate and compare only receipts.

The order comparison still holds. What fails is the extra demand that a fixed multiplier take these calendar gaps to the installed modular intervals. A varying rate, a different calendar or a separate physical phase reference remains possible. Reading an additional function of the same credit numbers cannot independently select the flight delay. A retained transition with a rate calibrated on different events could supply a new test.

Run `python3 -IBS read.py` here. The [reader](read.py) checks the receipt pairs on the pinned archives using the earlier loader. It also minimizes the wrapped error at 29 independently using rational arithmetic. The [earlier order replay](../vary.py) checks the calendars. No physical phase detector or conversion to seconds is assumed in the archive.
