# When the payment doors come back around

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers 8 and 10 can reconstruct a fraction of 3's spending over a complete cycle. It predicts the receipt totals at 19 and 40 on five new purchases. There is a reflected candidate at 10. They predict **99/70 versus 70/99** for a comparison of three releases on one station if the respective fraction tracks active mass.

[Forecast](CYCLE_PLAN.md) · [Signed records](cycles.json.gz) · [Replay](cycles.py) · [Physical predictions](AMPLITUDE.md)

## The measured fraction

After first clearance, pay X to 3 and $1040-X$ to 10 and clear. Repeat 104 times without resetting anything. Command, shift and route are zero. Keep thresholds 113 and 118. Each observer counts receipts N and issues I on its own signed book. A turn means one use of each of that observer's three outgoing doors.

At 3 the fraction $f_3=(I_3-N_3)/I_3$ measures net expenditure per payment. It does not identify which individual units came from a grant. At full turns, 8 and 10 each hear one third of 3's payments. Their payments back to 3 together give $N_3$. Thus these neighbours can compute $f_3$ from just their own books given the cuts and the full-turn guarantee. They need neither 3's grant log nor readings from 19 and 40.

**Prediction.** Recover $X=60216f_3/(104-87f_3)$ from that comparison. Withhold the two end books. Their totals must be $9984+12X$ and $22464-12X$. The [registered](CYCLE_PLAN.md) totals at the other six observers also held. The totals at 8 and 10 use some of the same inputs. The comparison with 3 uses the matching halves of their exchanges.

| X | First simultaneous door return | Net / issued at 3 | Receipts at 19 | At 40 |
|---:|---:|---:|---:|---:|
| 2 | 52 | 208 / 60390 | 10008 | 22440 |
| 3 | 104 | 312 / 60477 | 10020 | 22428 |
| 4 | 26 | 416 / 60564 | 10032 | 22416 |
| 317 | 104 | 32968 / 87795 | 13788 | 18660 |
| 723 | 104 | 75192 / 123117 | 18660 | 13788 |

Both priorities gave these results. The two traversals agreed on the complete signed books and peer marks. At X = 2, 3, 4 after **one** purchase, the (40, 8, 3) counts are (216,287,578), (216,287,577), (216,288,578). These have rank three even with arbitrary strictly increasing positive conversions by station. Over 104 purchases the raw count table has rank two, as required for the proposed square-root comparison. This shows why the choice of window matters. It neither rescues the single-purchase test nor licenses rescaling every time window by its square root.

## Why 104 works

The first simultaneous return for any integer $0\le X\le1040$ is after $104/\gcd(104,X)$ purchases, with the stated opening. To see necessity, let n count purchases and let $P_{vi}$ count v's doors to i. Any complete return requires
$$
 I_i=N_i+nX_i,\qquad 3N_i=\sum_v P_{vi} I_v
$$
where $X_3=X$, $X_{10}=1040-X$ and all other grants vanish. The equations have a unique solution. A walk taking each door with probability one third has a path to collection from each station, so a fixed finite power of the internal transition matrix has maximum row sum below one. Solving gives the [forecast](CYCLE_PLAN.md) scaled by $n/104$. In particular $I_3/3=n(193+29X/104)$ must be integral. This forces the stated divisor.

For sufficiency, at that divisor every proposed issue count is a multiple of three. A station cannot exceed its prescribed count first. It would have received at most the prescribed receipts and must keep its last unit. If service stopped short, the remaining issues at each station would equal its remaining incoming transfers by subtraction of the two balances. Hence no remaining issue could go to collection. Each worker with a remaining issue would have its last prescribed door pointing to another such worker. But these last doors lead along $23\to38\to21\to8\to3$ to collection, and directly to collection at 19, 40 and 10. No such set exists. This uses [the registered service](../../../SPEC.md) and the post-clearance door positions. It returns the doors and stock. The journals keep growing.

## Which source can fit?

Take equal blocks of 104 and the [stationary scan assumptions](AMPLITUDE.md#the-interval-from-the-records). Use the square roots of the counts only for **ratios of durations on matched blocks**, with fixed local gains. Put $z=(X-520)/520$. All counts have form $n_i(1+a_i z)$. If M increases with X then $5/13<B<1$ and $M=M_0(1+Cz)/(1+Bz)$ with $C>B$. This follows by eliminating the common normalization of the two clock comparisons.

Test a restricted class of independent readings. Divide the net spending at 3 by **one** station's total receipts or issues. Require mass changes proportional to changes of that reading with a fixed positive conversion. An unknown constant baseline is allowed. A divisor of slope b makes the reading proportional to $(1+z)/(1+bz)$. Its denominator must match B. Indeed the ratio of two successive increments on $-w,0,w$ is $(1+bw)/(1-bw)$, which is injective in b. Among all sixteen choices, all receipt slopes lie in $[-5/13,5/13]$. So do the non-donor issue slopes. The two donor issue slopes are $\pm145/338$. Thus **only 3's issue total** survives for net spending at 3. It gives
$$
 f_3=\frac{20}{39}\frac{1+z}{1+(145/338)z}.
$$
For net spending at 10 the same argument selects $f_{10}$, with z replaced by $-z$. Both survive. Other source definitions, including combinations of totals or functions of ordered records, are outside this uniqueness result.

These are attainable fits to the duration ratios. For example take zero baseline mass, $\lambda=0$, $M_0=1$ in arbitrary length units and $C=+1$ or $-1$ respectively. Set $t_i=(B-a_i)/(2(C-B))>0$, $R_i=2+1/t_i$, $g_i^2=(1-2/R_i)/n_i$ for all eight stations. The squared clock ratios follow by substitution. These are constructed effective accounts of counts. Independent evidence for the stationary band, placement outside the compact source and proper-time gains is still required.

## One comparison that would separate them

Use complete blocks at 312, 520 and 728. At one fixed station release a probe from rest and measure the initial inward fractional areal acceleration J on the probe's clock in common local units. In the stationary band $J=M/R^3-\lambda$. Its **two changes** eliminate the common background and the unknown proportionality. The first column of predictions below needs no square-root clock assumption. The rest use the [additional hypotheses and definitions](AMPLITUDE.md#one-train-fixes-the-two-readings) for the two normalized changes Q and the 8 to 3 oblique train A on 312.

| Source hypothesis | $(J_{520}-J_{312})/(J_{728}-J_{520})$ | $Q_{19}$ | $Q_{40}$ | A |
|---|---:|---:|---:|---:|
| Changes proportional to $f_3$ | 99/70 | 169/9240 | 169/504 | 193/18 |
| Changes proportional to $f_{10}$ | 70/99 | −169/504 | −169/9240 | 1/4 |
| Changes proportional to X | 1 | incompatible | incompatible | incompatible |

On the new 317 and 723 blocks and a balanced 520 block, the measured fractions at 3 and the balanced value 20/39 give **41039/29265** for the ratio of changes. The reflected candidate gives the reciprocal. These are additional release predictions. If a zero net fraction also means zero mass, the [tidal ratios](AMPLITUDE.md#a-separate-local-test-with-no-light-train) at balance must be 15/386 and 275/386 in the first case and exchanged in the second.

**Limit.** On a partial turn, a payment to collection can be invisible to both neighbours. See the [one-unit control](HIDDEN_PLAN.md). Neither these releases nor the oblique bearings have been measured. The source fraction is dimensionless. It recovers a budget split, leaving an independent measurement of source energy and the conversion to gravitational strength open. There is no measurement of G here.

Run `python3 -IBS cycles.py` for exact arithmetic over all 1,041 integer splits and replay of the five native splits. It checks the marks since clearance and every signed book. Run `python -B acquire_fronts.py --cycles` in the project environment for the [native comparison](acquire_fronts.py). A second collection reproduced all 15,131,122 uncompressed bytes.
