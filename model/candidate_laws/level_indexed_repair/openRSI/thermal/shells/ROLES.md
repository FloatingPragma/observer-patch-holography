# How much flight time fits between the recorded marks?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Use the two extreme purchases. A single clock rule, reading only local marks already received, fits the **9/4** rate contrast and leaves time for a positive stationary flight on every recorded link. A second rule fits **equal rates**. The first test separating a carried mark from an immediate direct pulse uses just two advances in each of two books.

[Three native repetitions](fronts.json.gz) · [Earlier comparison](FRONTS.md) · [Exact reader](roles.py) · [Release implication](RELEASE.md)

## Trial and clock hypotheses

Use the [registered starts](FRONT_PLAN.md), both commands and both priorities. Admit 1,040 at 10 ($X=0$) or at 3 ($X=1040$). On each copy the same choice repeats three times. Take one initial cut. At every receipt subtract the opposite counter at that initial cut from the latest carried mark. Keep carrying the count across **all three** laps. A nonpositive number refers to the earlier history. No service step supplies a time.

| Setting | Short role S, 96 receipts per lap | Long role L, 216 receipts per lap |
|---|---|---|
| $X=0$ | 19 | 40 |
| $X=1040$ | 40 | 19 |

The clock comparison assigns a common stationary interval of length D to each lap of a trial, with aligned boundaries. Compare dates in fractions of that lap. An opposite receipt known at a later receipt must precede it by at least $d=J/D$, where J is the optical separation. Allow further waits. D and J may vary across trials. Require positive local gaps and room for the last issue. These are tests of an order and a lower travel time. Assigning a vacuum geometry, identifying direct rays and calibrating a physical clock require additional measurements.

Divide proper readings by their fixed station gain and choose units so the proposed square-root periods are $p_S=2,\ p_L=3$. The ratio at 19 relative to 40 then changes by $(3/2)^2=9/4$. The equal-period control uses $p_S=p_L=1$.

| Clock input after the same initial cut | Supremum of a common lower bound on $J/D$ for these trials |
|---|---:|
| The observed local prefix | $1/64$ |
| Only the role and receipt number once the role is known, same normalized dates across commands and placements | $1/84$ |

Both choices of clock periods attain every smaller positive bound. A common lower bound means every link in every trial has at least that fraction available for flight. The equal-date restriction in the second row is an extra calibration. It can fail even when a rule based on the full prefix succeeds.

## How a clock learns its role

The first relative mark is always $-1$. Give that receipt the same local reading everywhere. The **second** mark is positive exactly at S. This distinguishes the roles on the promised two-setting panel.

* At S, the second mark is 2 for $X=1040$ and 4 or 1 for $X=0$.
* At L, the third mark is positive exactly for $X=1040$. The two possible clocks below agree there through receipt two.

Thus the richer rule can use a different table for each setting without receiving its name. The role rule discards this distinction. After recognition, a local receipt counter gives the lap and ordinal. These decoders were constructed on the measured panel. They make no prediction about an unknown funding menu.

## Building the dates

Group the tables by setting for the first rule. For the second rule put all the trials together. Within each group write the books in S,L order. At a given receipt of a given role take the largest opposite mark over the group. This is the strongest time constraint on common dates because opposite readings increase. It can combine comparisons from different runs. It does not create a message passing between those runs.

For the first lap set $h(i)=0$ when the maximum mark is nonpositive. Otherwise set $h(i)=1+h_{\rm other}(j)$ for maximum mark j. These heights are nondecreasing in each book. The checker computes them on the finite order.

| Group | Last height S | Last height L | Maximum N |
|---|---:|---:|---:|
| $X=0$ | 63 | 64 | 64 |
| $X=1040$ | 64 | 63 | 64 |
| Both placements together | 84 | 83 | 84 |

Extend each first-lap height by adding N for each completed lap. The reader checks that this increases by at least one on **every** recorded link, including marks referring to the preceding lap. Individually the extreme trials contain 64 alternating links. With the shared role dates the combined inequalities contain 84. Telescoping along the corresponding chain requires $Nd\lt 1$ for any proposed common flight fraction d.

For the converse choose $0\lt d\lt 1/N$ and $\epsilon=1/N-d$. At within-lap receipt $i=1,\ldots,n$ after k whole laps give the local reading, in gain-adjusted units,

```math
p\left(k+(1-\epsilon)\frac{h(i)}{N}\right) +\frac{\epsilon}{432}\bigl(p(i-1)+6\bigr).
```

The first reading is $6\epsilon/432$ before the role is known. At L the second height is zero in both setting tables. The [reader](roles.py) computes each proper reading from the available prefix alone and separately verifies the resulting comparisons.

In common lap units the small correction lies between zero and $221\epsilon/432$. It makes every local gap positive and leaves room at the end of a lap. Along a transfer the normalized date increases by at least $(1-\epsilon)/N-221\epsilon/432\gt d+\epsilon/1728$. Across a lap boundary the k term only improves this bound. Allow a further $\epsilon/1728$ in local units for the issue following each receipt. The order still fits. Taking $\epsilon$ arbitrarily small proves sharpness. The replay uses $\epsilon=1/(10N)$.

## What a common role calibration would predict for a release

The fractions need not be equal. Let $d_0,d_1$ be the **smallest** $J/D$ at each extreme setting over commands and priorities. For common role dates the first lap forces

```math
42d_0+42d_1<1 .
```

To verify it, count the setting of each link in a chain of inequalities. At each receipt retain the attainable count pairs from the previous local receipt. Also take the pairs at the largest opposite mark for each setting separately, adding one to the coordinate for that setting. Start at $(0,0)$, skip nonpositive marks and discard coordinatewise dominated pairs. This preserves every upper constraint for positive prices. At S receipt 96 the retained pairs include $(42,42)$.

Write $R_X=F_{19}/F_{40}$ for the lapse ratio on a trial attaining each minimum. With gains fixed across the trials, $|\log R_0|+|\log R_{1040}|\ge\log(9/4)$. On the [static vacuum and causal placement hypotheses](RELEASE.md#bound-registered-in-advance), the largest endpoint value of $|A|\tau$ at that setting is at least $|\log R_X|/d_X$. Thus some endpoint on one of the trials must have

```math
\boxed{|A|\tau>42\log(9/4)>34.05.}
```

If gains and role dates are common only within a command, command 0 gives pairs $(39,40),(40,39)$ at L receipt 216. Command 1 gives $(36,37),(37,36)$ at S receipt 96. Adding each pair of inequalities gives the corresponding factors $39.5$ and $36.5$ in place of 42. Without common role dates the individual 64-link test still applies. The sharpness proved above concerns available flight fractions. It gives no sharpness claim for an acceleration in a particular geometry.

## Why regular gaps are harder

Assume the 2 and 3 periods, aligned cuts and uniform gaps $1/n$ in lap units, including between successive laps. Let $\alpha,\beta$ be the first readings at 19 and 40 in gain-adjusted proper units. Suppose each station uses its own initial local prefix with no separate command or funding signal. The first mark and signed prefix at each station agree across programs. Each station can be long, so fitting all 216 receipts leaves $\alpha,\beta\le1/72$.

* At $X=0$, command 0, the mark $40[4]\prec19[2]$ requires $\alpha/2-\beta/3\gt 3/864$.
* At $X=1040$, command 1, $19[116]\prec40[52]$ requires $\beta/2-\alpha/3\gt 1/864$.

Their sum demands $\alpha+\beta\gt 24/864$, impossible. For **one anonymous first tick**, $\alpha=\beta$, command 0 alone already fails the first inequality. Allowing station-specific phases and a known command changes the conclusion. Command 0 alone admits $(\alpha,\beta)=(11,5)/864$ and command 1 alone admits $(10,10)/864$. Both pass every mark on all three laps for each funding choice and priority. This test uses the alignment and initial information just specified. A free shift of one station's entire interval is a different test.

## Could the marks themselves be direct pulses?

Assume the same normalized date $T_S(i)$ or $T_L(j)$ for each role and ordinal across the two settings **within one command**. Suppose each advancing mark j at S receipt i identifies a pulse sent at L receipt j and received at i with one constant delay per trial. This imposes $T_S(i)-T_L(j)=d_X$ for each such pulse. Use only advances in both books.

| Command | S receipts compared | L marks at the first S receipt, in setting order 0 then 1040 | L marks at the second |
|---|---|---|---|
| 0 | 2 and 7 | 4, 2 | 13, 14 |
| 1 | 2 and 13 | 1, 2 | 28, 26 |

The larger mark at a fixed receipt requires the smaller delay. Both rows reverse that ordering. Even allowing a different fixed delay in each trial cannot work. These are the earliest contradictions by reversal of two jointly advancing positive marks from L to S.

A second interpretation sends a pulse at **every** L receipt and samples the latest delivered one at S. Then $T_L(j)+d_X\le T_S(i)\lt T_L(j+1)+d_X$ whenever the next sender receipt exists. The same reversal argument applies even when a mark repeats. In command 0 use S receipts 2 and 6, with pairs $(4,2),(10,11)$. In command 1 use receipts 2 and 4, with pairs $(1,2),(7,5)$. The reader verifies minimality for this two-comparison test as well.

The marks are carried through intermediate payments that can wait. Their order alone permits both clocks above. A direct pulse comparison must independently identify emission and reception on a stable path and check the local timing calibration.

Run **python3 -IBS roles.py** here. The reader uses the signed endpoint books and the carried marks from all 24 extreme laps. Its timing and pulse tests are retrospective.
