# A return inside a return

**2a and 2b · bounded Level 202 · seed 1477 · q97.** At observer 110, one extra return can accompany **fewer new clock reports**. At observer 147, two reports agree on the length of an interval and disagree by a whole reference round about the position of the middle stop. These are tests of how a clock could read the signed books.

[Preparation](../../CLOCK.md#what-was-measured) · [Timing assumptions and matches](../fork/PROOF.md) · [Earlier rate comparison](../rates/README.md) · [Native traces](registrations.json) · [Exact replay](check.py)

## What 110 and 79 can actually check

Use the unextended moved purchases A and B from the cut at 18’s lifetime receipt 57. Read lifetime credits at the named observers. Follow first-service payments between intake closes by contact and ordinal. Both priorities at 27 give these two paths.

```text
110[21] → 79[35] ────────────────────────→ 110[22]
110[30] → 79[46] → 108[40] → 79[47] → 110[31]
```

79 issues to 108 and then to 110 on both paths. On the first, 79 has just received from 52 and 110 and can pay twice. On the second, 79 receives from 108 between those two issues. The additional tick on 79’s clock is on the books. This follows matched payments without assuming the identity of an individual unit after it joins a balance.

| What 110 sees | From 21 to 22 | From 30 to 31 |
|---|---:|---:|
| Own receipt increments | 1 | 1 |
| Latest credit of 79 | 32 → 35 | 45 → 47 |
| Complete gap at 79 inside the displayed path | 0 | 1 |
| Duration if all directed close delays repeat | 1 round | 2 rounds |

The nested gap is independently visible. 79 hears 110’s mark 30 at both 46 and 47. In a separate registration 108 hears 79’s 46 at 40, and 79 hears 108’s 40 at 47.

**A weaker timing test.** In comparable units, the second duration minus the first equals the time at 79 from 46 to 47 plus the change in the sum of the two outer legs. These legs include handling. If their sum falls by less than the nested gap, the second wait must be longer. This needs no rate assumption elsewhere. Without a bound on that change the books still allow different waits.

## What a latest report loses

Let $M_i$ be the vector of increments in the latest credit learned from each writer between 110’s receipts $i$ and $i+1$, including its own increment. Compute each mark by counting that writer's receipts in the causal past, including the opening. The only positive entries of $M_{30}$ are 2 from 79, 1 from 108 and 1 from 110. **Only 108 gains more than in $M_{21}$.** It is on 110’s own lane and cannot be registered directly as its peer. Even combining every directly registrable peer, a fixed function nondecreasing in each increment would put the second wait at or below the first. That contradicts the weaker timing test whenever its premise holds.

Now assume one positive repeated delay per directed contact between matched closes within this purchase. Allow arbitrary observer origins and constant positive unit conversions. Call 110’s duration from 21 to 22 one round $R$. The payment equations also give one round for 79’s nested gap. Under this assumption the two waits have ratio two, so the nondecreasing reader must miss at least one by a relative error of at least one third.

**Even allowing all 241 writers** as separate inputs cannot rescue any fixed nonnegative weighted sum of their increments at 110. Write $j=12$ on A and $j=16$ on B. On both books, component by component,

$$
M_{15}+3(M_j+M_{23})+5M_{21} \ge 12M_{30}.
$$

At 79, 108 and 110 both sides give 24, 12 and 12 respectively. Every other entry on the right is zero. The payment equations in the same order give $3R+3(3R)+5R=17R$ on the left and $24R$ on the right. A relative error bound $e$ on every one of the five gaps therefore requires $17(1+e)\ge24(1-e)$, or **$e\ge7/41$**. This exclusion allows zero weights and a free scale. It leaves readers using the sequence, memory or changes in handling open.

## Can 147 distinguish two earlier waits at 110?

On B compare the proposed ratios **2 and 23** for 110’s waits from 12 to 13 and 13 to 14. These alternatives arose from restarting a causal count at the purchase or carrying a longest-chain count through the opening. Here we test the ratios in isolation. Reproducing a ratio does not validate all the dates of either counter.

Write $[i,j]_u$ for the interval at observer $u$ in units of $R$, and $x=[12,13]_{110}$, $y=[13,14]_{110}$. Under repeated directed close delays, the **exact** allowed region on B is

$$
1<x<4,\qquad 0<y<3,\qquad x+y<5.
$$

Both ratios survive. The local fraction $F=[8,9]_{147}/[7,9]_{147}$ distinguishes them. No synchronization of the two observers is needed.

| Proposed $x/y$ | Allowed $y$ | Required fraction $F$ at 147 |
|---|---|---|
| 2 | $(1/2,5/3)$ | $(3/14,8/21)$ or 21.43% to 38.10% |
| 23 | $(1/23,4/23)$ | $(24/161,27/161)$ or 14.91% to 16.77% |

An independent fraction reading with absolute error below $15/644$ (about 2.33 percentage points) separates the two bands. A reading can exclude both. With more stops at 147 one could recover both waits from its own clock. Divide local durations by one twelfth of its interval from 6 to 7. Then $x=8-[5,6]_{147}$ and $y=[8,9]_{147}-1$.

**Proof.** Write $r_{uv}$ for the sum of the two directed delays in rounds. The replay sums signed contact delays on paths to each close and eliminates the constraints from the remaining arrows by exact arithmetic. It gives

* $[16,17]_{110}=x-1$, $[23,24]_{110}=4-x$ and $[12,15]_{110}=5$.
* $y=r_{110,147}$ and $y+r_{147,184}+r_{184,145}=3$.
* The four consecutive gaps from 5 through 9 at 147 are $8-x,12,6-y,1+y$.

Strict order and positivity imply the bounds. For sufficiency the [five corner assignments](vertices.json) satisfy the weak inequalities at $(1,0),(4,0),(4,1),(2,3),(1,3)$. Each entry lists $x,y$ and changes from a uniform contact cost of one in units of half a round. The replay checks each assignment against all 9,801 signed entries and 4,801 matched close equations at each priority. Uniform costs give the strict interior point $(2,1)$. Every interior point is a convex combination of the corners with positive weight on that strict assignment. Intersecting with $x=qy$ gives the table since $F=(1+y)/7$.

## Why the native marks have not settled it

At 147 read the latest reports at 7, 8 and 9. Each row comes from a separate native registration. Both A and B give the same triples. The source durations in the table follow already from the repeated directed delays, with no assumption of equal rates for forwarded reports.

| Source | Delivered credits | Source intervals in rounds | Fraction if delivery age stays fixed |
|---|---|---|---|
| 56 | 30, 33, 34 | 5 then 2 | 2/7 |
| 170 | 28, 33, 34 | 4 then 3 | 3/7 |

Both source intervals total seven rounds, just as at 147. Yet the first answer lands in the band for 2 and the second outside both bands. Even a separate constant rate for each source cannot fix the disagreement because the outer total fixes both rates. From 7 to 8 the changes in report age are $1-y$ and $2-y$ respectively. **Their difference is one round** for every allowed dating. At least one absolute change reaches half a round. The bound is attainable on B at $y=3/2$. A clock using raw receipt increments instead would give 1/4 and 1/6. These also disagree.

**A second check at 4.** Add the stronger hypothesis that every observed two-way round costs $R$. Even then $T=[10,11]_4$ is free. At 4’s stops 8,10,11 the marks of 75 are 44,70,80. The two source intervals span 23 and 10 rounds. At stops 9,11,12 the marks of 227 are 3,6,9, spanning 15 and 19 rounds. Under constant relative rates for the latest reports, the former gives $T=10[8,10]_4/23$ and the latter $T=15[9,12]_4/34-[9,10]_4$.

| Purchase | From 75 | From 227 |
|---|---:|---:|
| A | 10 | 355/34 |
| B | 240/23 | 9 |

This rules out replacing the [matched path comparison](../rates/README.md) by these latest reports under common rounds. The readings do not decide a physical duration. Separating propagation and handling, and calibrating a clock independently of these reports, remain open.

## Replay

Run `python3 -IBS check.py` here. With NumPy and the native compiler, `python3 -IB acquire.py` repeats seven registrations, two purchases, two priorities and both service traversals. The registrations were selected after inspecting the records. Each checks the original opening and signed books. Joint use of the traces requires matching these replays. The calculation of the timing region needs no numerical optimizer.
