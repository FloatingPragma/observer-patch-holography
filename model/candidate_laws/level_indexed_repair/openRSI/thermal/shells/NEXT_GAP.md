# When can an observer set the next interval?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers 19 and 40 each count local receipts. Each receipt also tells its reader how far the other observer had got. On [seven preparations](SEVEN_PLAN.md) a single pair of local clocks can respect every such comparison, even with equal periods between successive first receipts of purchases. The individual gaps must vary. The amount depends on which reports the reader may use.

[Plan](NEXT_GAP_PLAN.md) · [Native histories](seven.json.gz) · [Signed replay](seven.py) · [Clock replay](next_gap.py) · [Three original preparations](THREE_REPLIES.md)

## What transferred?

Repeat a grant of total 1040 for 104 purchases without resetting. Use command, shift and route zero, thresholds 113 and 118. Read each priority separately. Count from first clearance. A mark is the latest count from the other station carried to the reader, relative to that opening.

The [frozen tables](https://github.com/FloatingPragma/observer-patch-holography/blob/b4f3729947558cb7a3b0ef62c4a708dca3d658be/model/candidate_laws/level_indexed_repair/openRSI/thermal/shells/next_gap.py) used the first three purchases of rows 1, 2 and 7. Each station tried to recognize its own first sixteen marks and predict both counts per purchase, 198 at 19 and R at 40. In the table a dash means an unrecognized history. Both priorities gave the same result.

| Row | R from 19 | R from 40 | R received at 40 | First difference from the training case of that size |
|---|---:|---:|---:|---|
| 1 | 150 | 150 | 150 | Training |
| 2 | 147 | 147 | 147 | Training |
| 3 | 147 | 147 | 147 | None at either end |
| 4, 5 | 144 | — | 144 | Receipt 7 at 40 |
| 6 | — | — | 144 | Receipt 7 at 40 and 9 at 19 |
| 7 | 144 | 144 | 144 | Training |

**Three of four new settings failed.** Supplying the table for the correct R passed every timing inequality even on the misses. A shared hint before receipt 10 saying whether R is 144 would suffice. All three tables agree through receipt 9. On a yes, follow row 7. On a no, use the frozen local decoder. That hint is extra information. The following fits use all seven settings without a hint. They are retrospective.

## A sharp limit from two histories

Use one deterministic rule per station with the same initialization, time origins and constant relative conversion across the seven trials. Compare dates in either observer's units. Require each mark from within the block to refer to a strictly earlier receipt. Allow arbitrary waits. Let a and A bound all gaps at 19 from below and above, b and B likewise at 40. Take the extrema over the whole menu. Write $K=\max(A/a,B/b)$.

| Information available when dating receipt i | Infimum of K |
|---|---:|
| Local history through i−1, so the next gap is already set | 1.38243155… |
| Local history through i, including the arriving mark | 1.37282024… |
| Trial identified in advance, or the shared hint above | 1.366537… |

The last line uses the [whole-block lower bound](TICK_SPREAD.md) on row 1 and the forced tables on all seven. The first two lines also allow the signed local postings. Neither station gets a grant. In rows 1 and 6 the debits and credits agree through receipt 12 at 19 and 10 at 40. The marks agree through receipt 11 at 19 and 9 at 40, then differ.

Put $d=0$ for a preselected gap and $d=1$ when including the arriving mark. The dates of 19[12−d] and 40[10−d] must coincide with their respective copies between the two trials. Call them X and Y. Only two additional comparisons join the histories.

* In row 1, 19[18] carries 40[16]. Hence $X+(6+d)A>Y+(6+d)b$.
* In row 6, 40[43] carries 19[77]. Hence $Y+(33+d)B>X+(65+d)a$.

In row 1, 19[80] precedes 40[51], and 40[136] precedes 19[168]. Thus $A>pb$ with $p=85/88$. Add the two inequalities and use $b/a<K/p$. This gives

$$
(33+d)K^2-(6+d)(1-p)K-65p-dp>0.
$$

The first two limits are the positive roots. The argument needs agreement of the two early dates across trials. An independent phase shift per preparation or an additional reading that distinguishes the trials earlier removes that step.

## Why these limits can be approached

The replay compiles a table from the first three purchases per setting. A cell is indexed by station, the allowed prefix of at most sixteen marks, and local receipt position. Equal keys get equal dates. Each station can identify R on this menu after sixteen receipts. Repeat the second purchase's dates with period $90+R$ in comparison units. Impose that period on the first-to-first and last-to-last intervals from purchase one too. This period is a choice for the construction.

For a parameter x, try gap bounds

$$
[a,A]=[1,px],\qquad [b,B]=[x,(65+d+(6+d)(1-p)x)/(33+d)].
$$

Each constraint is a lower bound on a difference of dates. The integer replay constructs dates and checks them against every mark and every gap over all 104 purchases. First allow ties on carried marks. Test x at 1.431 and 1.432 for d zero, 1.421 and 1.422 for d one. In each pair the root divided by p lies between the endpoints. Interpolating dates is valid because the bounds are affine. At that x both upper ratios equal the root.

For strict order the replay widens both ends of each gap interval by one millionth and requires at least that much separation for every carried mark inside the block. It succeeds at x equal to 1.431223 and 1.421273 respectively. Mixing any positive fraction of these strict dates into the corresponding limiting table gives strict dates arbitrarily close to the bound. The old tables use the [earlier interpolation](TICK_SPREAD.md) at 7/5 and 3/2 with a strict witness at 3537/2500 and margin 1/10000.

**What observers could check next.** There are 103 measured first-to-first pairs in 104 purchases. Both fits permit equal durations for those intervals within a trial. A calibrated pair of transitions spanning those same receipts could disagree with that choice. A fit to endpoint order gives neither a duration in seconds nor a division of a wait into propagation and service. It cannot decide gravitational time dilation, a ray's deflection or the fall of a released body.

Run `python3 -IBS next_gap.py` in this directory.
