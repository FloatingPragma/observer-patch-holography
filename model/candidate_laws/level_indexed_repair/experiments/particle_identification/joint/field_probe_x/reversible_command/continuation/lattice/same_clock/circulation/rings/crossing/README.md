# Reading the loops at each crossing

**2a and 2b · Complete Level 1.** Observer 7 can use each arrival from 0 as a mark and 0 can use each arrival from 7. The two parties agree which payment crossed in each direction. On **all 6,120 directed contact and opening pairs in 30 releases** the number of local receipts from one mark to the next varies. Neither direction gives reflection-positive data in any of the four pooled panels, even when the analysis keeps only windows with equally spaced receipts.

## Shared crossings

Use the [same two loops, books and scalar $Q=J^2+K^2$](../README.md) and the [planned tests](PLAN.md). Start with the first 22 releases. Match payments by sender, receiver, ordinal and payload. Read Q at the receiving register R through each marked receipt. Up means the receiver has the higher register number. Down reverses the roles. Sum across the 102 contacts in each direction. For consecutive marks write $D_i=Q_{i+1}-Q_i$. At lag $k$ sum $-D_iD_{i+k}$ once per complete window. Each sum must be nonnegative for the exact window averages to describe a stationary time-even scalar with reflection positivity.

| Openings | Direction | Lag 1 | Lag 3 | Lag 7 | Equal spans, lag 7 | Equal windows / all at lag 7 |
|---|---|---:|---:|---:|---:|---:|
| First six | Up | 562,114 | 36,412 | −10,073 | −1,586 | 31,539 / 100,735 |
| First six | Down | 519,766 | 36,834 | −7,172 | −891 | 33,248 / 100,486 |
| Other eight | Up | 713,072 | 58,187 | −30,121 | −1,025 | 42,337 / 133,864 |
| Other eight | Down | 680,047 | 48,384 | −18,215 | −524 | 44,175 / 133,535 |
| Eight reversed priority | Up | 741,601 | 60,081 | −20,900 | +298 | 43,409 / 133,926 |
| Eight reversed priority | Down | 746,608 | 57,898 | −20,309 | −472 | 45,615 / 133,595 |

**Why +298 still fails.** On each nine-mark window take the four forward differences to the left of the middle mark, ordered from the center outwards, and likewise to the right. Call the vectors L and R′. Reflection reverses the sign of the difference. Thus $-\sum(v^T L)(v^T R')$ must be nonnegative for every real weight vector v. On those 43,409 windows, twice this quadratic form restricted to the second and fourth differences has diagonal 5,134 and 596, with off-diagonal 3,099. The second difference minus twice the fourth gives **−2,439**. All eight gaps in each window are the same positive number of receipts. The gap may differ across windows.

## Does using the signal itself as a mark cause the failure?

Both other payers U at R lie on one circuit each. Using their deliveries as marks passes the four-difference test in two of twelve panel, direction and selection combinations. Neither pass repeats across all panels.

Each U also has a payer W outside both circuits. At every W to U receipt look back to the latest R to U payment already received. Date Q by R's last receipt before that issue. Omit marks without such a date. Keep repeats in the unfiltered test. This preserves the detector and adds a causal delay. No statistical independence follows.

With these outside marks **all 18 unfiltered sums at lags 1, 3 and 7 are positive**. Yet the same matrix test fails for both selections in every direction and panel. One combination selected after testing, $v=(-1,4,0,-2)$, gives these unfiltered sums.

| Direction | First six | Other eight | Eight reversed priority |
|---|---:|---:|---:|
| Up | −251,090 | −207,922 | −40,894 |
| Down | −43,081 | −738,450 | −695,528 |

## Eight further releases

After seeing those three panels we fixed one combination for each marking rule and [predicted six signs](PLAN.md#further-forecast-after-the-first-three-panels) on eight more whole spheres. **Five predictions held.** With shared marks use twice the fourth difference minus the second. With outside marks keep the combination above.

| Direction | Shared, all | Shared, equal spans | Outside, all |
|---|---:|---:|---:|
| Up | −15,150 | −2,851 | −391,469 |
| Down | −140,200 | −935 | **+1,257** |

The shared combination gives a negative sum in every direction, panel and selection, including the earlier twelve tests. Any nonnegative mixture of these sixteen window distributions still fails that same inequality. This need not hold for arbitrary weights within one panel.

All six separate outside lag sums on unfiltered windows remain positive. The forecast for the combined outside reading in the down direction missed. The broader matrix test still fails in both directions, with and without the equal-span restriction. On unfiltered windows its principal minor for the second and fourth differences is negative in both directions. That result leaves the missed forecast intact.

These are exclusions for exact empirical distributions. Windows overlap, and the choice of marks, finite stopping and equal-gap selection can each bias the sample. The tests establish neither constant proper duration per mark nor a population bound on fluctuations. No energy is inferred.

Run `python3 -IB check.py` with NumPy, adding `--native` and a C compiler for both native panels. For the first three panels the reader prints stream counts, constant spans, missing dates, repeated dates and gaps. For each selection it gives window counts and sums, the counts of negative, zero and positive lag-three stream sums and a negative principal minor's zero-based indices when present.
