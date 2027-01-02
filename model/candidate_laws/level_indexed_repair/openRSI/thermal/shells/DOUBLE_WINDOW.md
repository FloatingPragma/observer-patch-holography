# Did 40 receive the payment before 23 finished paying?

**2b · OW-26/27 · bounded Level 202 opening 1486.** At 23 the seventh payment to 40 is the first issue of a double payout. The signed books leave the order of receipt and payout completion open. Local timing fractions give an exact test for which orders still fit. Even without measuring the fractions, the books exclude a simple timing comparison at reversed priority.

[Signed books](extra_ten.json.gz) · [Exact replay](double_window.py) · [A proposed pilot at 23](HALF_GAP.md) · [Clocks priced by the advancing mark](RELAY_MARK.md)

## Ten events

Use command one, shift and route zero, thresholds 113 and 118. In O give N each to 21 and 38 at first clearance with N from 40 to 120 in steps of 20. Work at each intake priority separately. Match payments by ordinal on each directed contact. For payment j from 23 to 40 use the following readings.

* $C_j$ is completion of the payout at 23 containing the issue.
* $R_j$ is receipt at 40.
* $T_j$ is receipt at 23 of the return that 40 issues just after its receipt j for the three j considered.
* $S_7$ is the issue of payment 7 at 23. It precedes the second issue of that payout.

| Payment j | 4 | 7 | 10 |
|---|---:|---:|---:|
| Posting of issue at 23 | 20 | 39 | 56 |
| Posting of completion at 23 | 20 | 40 | 56 |
| Posting of return at 23, ordinary priority | 22 | 42 | 58 |
| Posting of return at 23, reversed priority | 21 | 41 | 57 |

The [reader](double_window.py) propagates the preceding selected events through every signed posting and directed match. On all ten trials their entire induced order is

```math
C_4<R_4<T_4<S_7<\lbrace C_7,R_7\rbrace <T_7<C_{10}<R_{10}<T_{10}.
```

The two inside braces are incomparable. This uses book order and matched issues. Treating the entire payout as one indivisible dated operation adds a premise. Timing $S_7$ separately requires resolution within a payout.

## A sharp interval without a common clock rate

At 23 express local readings in units of $C_{10}-C_4$ with origin at $C_4$. Write $s,c$ for the normalized dates of $S_7,C_7$. Write $u,v,1+w$ for those of $T_4,T_7,T_{10}$. The order requires $0\lt u\lt s\lt c\lt v\lt 1$ and $w\gt 0$. At 40 use only the fraction

```math
r=(R_7-R_4)/(R_{10}-R_4),\qquad 0<r<1.
```

Allow any positive stationary conversion and any origin between the two clocks. In 23's units the possible dates t of $R_7$ are **exactly**

```math
\max(s,r)<t<\min(v,r+(1-r)u+rw).
```

Indeed $R_4$ can be anywhere in $(0,u)$ and $R_{10}$ anywhere in $(1,1+w)$. Their interpolation with weight r covers the open interval from r to $r+(1-r)u+rw$. For an explicit choice use the same fractional position in both open windows. A unique positive affine map then puts the two endpoint readings of 40 at those dates. The order also requires $s\lt t\lt v$. These conditions suffice. All other postings can be inserted by a topological traversal with a small positive step after the latest assigned predecessor, since the finite set of strict margins is positive. No further station dates are prescribed here.

An empty window rejects the timing inputs. For a nonempty window, if c lies at or below the lower endpoint the payout finishes before receipt. If c lies at or above the upper endpoint, receipt precedes completion. If c is inside, both orders fit. In particular, **$c\le r$ suffices for completion before receipt**. Two midpoints are one example. For the first implication alone there is no need to resolve $S_7$. With uncertainty, apply the test to all admissible fractions.

## What the native indices can exclude

Try assigning the seven named dates on 23 by posting number. Give 40 equal durations between receipts 4 and 7 and between 7 and 10. In posting units $R_7$ must be later than 39 and earlier than the mean of the return dates 4 and 10. At ordinary priority this gives **39 to 40**, strictly between issue and completion. The receipts 21.5, 39.5 and 57.5 in the same units witness feasibility on this domain. At reversed priority the required upper endpoint is **39**. No stationary conversion works. This exclusion uses no proper time per issue as a fact. It rejects that assignment to the selected events.

At reversed priority, if 40 retains the midpoint, the time from return 4 to issue 7 at 23 must be **shorter** than from issue 7 to return 10, although both span 18 signed gaps. This is a prediction for an independent timer. With arbitrary dates at 23 both orders are possible even if 40 records the midpoint. For example on either priority use $C_4=20,T_4=22,S_7=36,T_7=42,C_{10}=56,T_{10}=58$ and receipt dates 21, 39, 57. Both 38 and 40 work for $C_7$. These are controls on the order argument. The archive contains no measured proper durations.

Run **python3 -IBS double_window.py**.
