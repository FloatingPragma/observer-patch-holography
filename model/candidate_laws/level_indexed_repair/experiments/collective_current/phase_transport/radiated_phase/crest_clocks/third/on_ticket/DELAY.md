# Can the reply policy tell an observer when the answer left?

**No. One bit of the local record can supply the missing distinction.** At R (62742), after a receipt from F (62737), ask whether R has already paid F since that receipt. The two answers suffice to assign compatible reply phases across the whole panel. They do not determine their values. This calculation on level-indexed repair v0.1 concerns the [two receipt clocks](README.md). The final law remains open.

## 2a · Why even four separate policy phases fail

Use one dating for all choices of marks on the same direction books. Each R tick is a receipt from F. A reply phase measures time since the most recent R tick. Suppose each wait policy always sends its marked reply at one fixed phase. Compare these entries, numbered from one in R's own book, on the full [transfer trains](transfer.json.gz).

| Traffic radius and gap | R tick | R entries used by the writers | Consequence |
| --- | ---: | --- | --- |
| 48 and 2 | 9 | 52 for prompt, 57 for period | Prompt phase below period |
| 48 and 2 | 11 | 64 for both prompt and third | Prompt phase equals third |
| 60 and 6 | 16 | 94 for period, 99 for third | Period phase below third |

The three conditions contradict one another. Both windows give the same witness. Two policies can mark the same payment in different exchanges. Ignoring that match would miss the equality. The exclusion assumes unchanged dates under relabelling and phases common across preparations.

## 2b · The exact range with a local distinction

Keep F receipts from 63112 at the integers and R ticks at the integers plus an offset $c$ between zero and one. Give the first R payment to F since the latest R tick phase $e_0$ and each later **marked** payment phase $e_1$, applying these dates only to the union of the tagged exchanges. Use outward duration $x$ and return duration $y$ on those exchanges. Other payments have no prescribed delay.

The compatible region is exactly

$$0<x<c,\qquad 0<e_0<e_1,\qquad y>0,\qquad c+e_1+y<1.$$

**Necessity.** F issues after its tick $k$ and R receives at its tick $k$. R sends after its tick $j$ and F hears the reply before its tick $j+1$. The ordered pair at entries 52 and 57 needs strictly increasing phases. The [reader](delay.py) checks the brackets at both ends and matches the reply by payment number.

**Sufficiency.** The 16 marked [survey histories](survey.json.gz) share eight underlying records through settlement. The 144 marked transfer histories share 36 through the recorded cut. For each group the reader checks equality of every direction book (17 stations in the survey and 15 in the transfer), then pins the union of the marked exchanges, giving any shared event just one date. Of the 24 survey replies, 22 are first and two later. Of 208 transfer replies, 186 are first and 22 later. These totals count replies under each policy.

The [precedence check](chronology.py) finds strictly positive slack along every pinned path for each of the two assignments below. All times in the table are phases within an F period, in sixteenths.

| F tick | F sends | R tick | First reply leaves | Later reply leaves | First arrives | Later arrives |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 4 | 8 | 10 | 11 | 12 | 13 |
| 0 | 4 | 8 | 10 | 13 | 12 | 15 |

Compare $e_1-e_0$ with $y$. For a smaller difference use the first row, for a larger one the second. Map the seven columns to

$$0,\ c-x,\ c,\ c+e_0,\ c+e_1,\ c+e_0+y,\ c+e_1+y.$$

Their time order agrees with the chosen row. Interpolate strictly increasingly in **time order** between the listed phases, fixing the end of the period. Apply this same map to every date in every period. It preserves all book orders and all matched precedences. At equality average two valid datings with the same parameters except for equal and opposite small changes to $e_1$. All strict precedences remain strict. This proves sufficiency without putting a duration on an issue count.

With $c=1/2$ and both phases free, any reciprocal duration strictly between zero and half a period still works. If only one policy is dated at a time, a single reply phase of $1/8$ permits exactly $0<D<3/8$ for reciprocal travel. A joint dating cannot impose that single phase across policies.

## A stricter test with the buyer

Now also constrain [two ordinary payments](phase_window/FOUR.md) at the buyer B (62832). In each of the 24 periods with two distinct return receipts, take F's next payment to B after the first receipt and the next receipt from B after that issue. Match each by its ordinal on its lane. B receives before paying. In 14 periods the buyer payment comes back after the second tagged receipt, still before the closing tick. In ten it comes back **between the two receipts**. For example, on the radius 60, gap 6 full train, F hears R at 95 and 99, pays B at 96 and hears B at 97. No tag or echo from B is assumed.

Suppose **all tagged legs and these buyer legs** share duration $D$. Keep the equal clock rates and offset $c$. The exact region is

$$0<D<\min(c,(1-c)/3).$$

In the ten enclosed cases the first R reply and both buyer legs follow R's tick and finish before the next F tick. They need $3D<1-c$. The outward request needs $D<c$. At $c=1/2$ this gives **$D<1/6$**. With the offset free it gives $D<1/4$, in agreement with the [four-leg bound](phase_window/FOUR.md). These are bounds under an extra delay hypothesis. The two example durations below concern tagged legs alone.

To see sharpness, the reader pins the following phases at $c=1/2$, $D=1/8$, $s=1/40$ and verifies positive slack across every record. For any interior point use a positive $s$ at most $\min(D/2,(1-c-3D)/5)$.

| Event | Reference in fortieths | New phase |
| --- | ---: | --- |
| F sends request | 15 | $c-D$ |
| R tick | 20 | $c$ |
| First reply leaves R | 21 | $c+s$ |
| F hears it | 26 | $c+s+D$ |
| F pays B | 27 | $c+2s+D$ |
| B receives | 32 | $c+2s+2D$ |
| B pays on an enclosed exchange | 33 | $c+3s+2D$ |
| Later reply leaves R | 34 | $c+4s+2D$ |
| B pays on the other exchanges | 34.5 | $c+4.5s+2D$ |
| F hears B on an enclosed exchange | 38 | $c+3s+3D$ |
| F hears the later R reply | 39 | $c+4s+3D$ |
| F hears B on the other exchanges | 39.5 | $c+4.5s+3D$ |

The new column increases strictly down the table and ends before phase one. Interpolate as above. The construction assigns the same dates to shared events across all wait policies. No positive lower bound on $D$ follows.

## What extra reading could separate the examples?

Let F time the interval from its own marked issue to its own receipt. Subtract the whole $j-k$ periods counted at R. With equal rates the unknown constant offset cancels. The remainder is $x+y+e_i$. For a first reply independently calibrated to $e_0=1/8$, reciprocal durations of $1/8$ and $1/4$ give remainders of $3/8$ and $5/8$. A local comparison against a half-period after those whole periods, with total error strictly below $1/8$ period, would separate them. The books supply neither this fractional comparison nor the phase calibration. Without the latter even an exact remainder leaves the split between flight and reply open.
