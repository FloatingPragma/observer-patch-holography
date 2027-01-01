# Which comparison at 110 survives the reply?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202.** Observer 110 hears from 79, pays 147, then hears from 147. How long was this interval compared with a previous return through 79? Five purchases have identical signed payment books at 110 and all three neighbours. **Two earlier readings from 75 identify which purchase took place.** Both readings are delivered to 110 before the interval starts.

The answers about duration need a calibration premise. Assume a repeatable positive delay from intake close to intake close along each directed contact within one purchase. The five purchases then give disjoint answers, even if every contact can change its price between purchases. The direct result about the earlier reports and their retention needs no duration premise.

[Selection survey](all.json.gz) · [Prediction before the new instrument](PLAN.md) · [Delivered records](marks.json.gz) · [Recognition checks](readings.py) · [Clock equations](compare.py) · [Six signed sums](sums.json.gz)

## What was measured

Start with the [two q97 openings](../../../../experiments/tidal_shape/loops/SOURCE.md) after 18's credit 57, seed 1477. The grants at 5,12,25,35,27 that prepare A and B are respectively $(3,3,0,0,0)$ and $(4,1,1,0,0)$. For the purchase give seven units each to 0,5,12,14,25,27,29,31,44,46,50,71 and move one unit from 46 to 14. Denote these two purchases by A and B. The numbers in the first column below mean one extra unit at that buyer on A. Test all twelve possibilities. **Exactly 0,5,14 preserve 110's entire signed book.** All three preserve the neighbours' books too.

Count receipts on 110's clock from its own opening. Write $G$ for the interval from lifetime credit 28 to 29 and $D$ for that from 21 to 22. For each credit $n$ read the latest credit $M_n$ of observer 75 that has reached 110 by then. A payment can forward a mark. This is the [passive comparison rule](../../../../SPEC.md).

| Purchase | $M_{25}$ | $M_{26}$ | $M_{28}$ | $M_{29}$ | Implied $G/D$ |
|---|---:|---:|---:|---:|---:|
| A | 80 | 82 | 84 | 93 | 39 |
| 0 | 78 | 81 | 82 | 93 | 27 |
| 5 | 79 | 81 | 87 | 93 | 28 |
| 14 | 76 | 81 | 87 | 93 | 31 |
| B | 78 | 80 | 87 | 93 | $(34,37)$ |

The [first acquisition](acquire.py) selected these purchases. An analysis of payment ancestry suggested 75 as the other reader. We then [designated 110 and 75](marks.py) and tested the first two mark columns and the interval predictions on both service traversals and both receiving priorities at 27. The entries matched, including the changed priority on the three new purchases. For each of the twenty new credits at 110 we independently counted the receipts of 75 in its causal past. All marks above 75's opening credit of 40 agree with that count plus 40. No sorting by a scheduler date enters the reconstruction. These are paired checks on selected purchases. The search for the reader and the purchases was exploratory.

## What could a part of the observer know?

The [native opening check](prehistory.py) compares all earlier signed entries, including the directed partner, and the local door and priority tables. In the order 110,79,83,147 the four lengths are 21,38,26,7 through the cut and 40,56,32,22 after it. **Even the four full signed books together are identical.** The seven-event causal interval including both ends of $G$ is the same as well. The four interior entries at 147 are receipt from 110, issue to 188, receipt from 184, issue to 110. The other three are at 110. No claim of equality includes all accessible comparisons.

An independent check uses 52, two contacts away. Number its entries after the cut starting at one. Report three bits.

1. Did 52 hear from 35 at either entry 14 or entry 53?
2. Is entry 54 a receipt?
3. Did 52 hear from 35 at entry 19?

In table order these give 100, 110, 010, 000, 111. All three bits are available by 52's entry 56, which reaches 79 at entry 41. Entry 44 at 79 then reaches 110 at credit 26. This verifies a causal route for a comparison. The native messages measured in the table carry the mark of 75. The three bits at 52 were read separately.

For a specified preparation family, a fact available to a composite passes to a component exactly when the fact takes the same value on all preparations with the same component record. Necessity follows because the component receives the same input. For sufficiency give each record the common answer. A component's fact passes to a composite that keeps the record or enough to infer it. To call the fact shared, apply the test to each reader after the allowed exchanges. With a declared prior, the probability given a coarser record is the weighted average of the probabilities given its refinements.

Here the two actual marks at 25 and 26 distinguish all five purchases. No earlier post-cut prefix of marks and signed entries at 110 does so. Purchases 0 and B agree all the way through credit 25. The input to this test consists of the signed records and the marks delivered from the cut onwards. Other instruments or earlier marks could change it.

## What does forgetting cost?

At 29, 30 and 31 **every current mark is 93**. Retaining the pair at 25 and 26 still gives the exact answer. This loss on a reader of only the current value reverses no witnessed event.

Give the five preparations equal weight, independently of priority. At credit 26 allow a register with $d$ distinguishable symbols to store a summary of the pair. At the later test supply only the current mark, signed books, credit number and that register. The optimal probability of naming the preparation is
$$
 P_d(n)=
 \begin{cases}
 (2+\min(d,3))/5 & n=26,27,28,\\
 \min(d,5)/5 & n=29,30,31.
 \end{cases}
$$
In a group of $m$ labels sharing the current mark, at most $\min(d,m)$ can be decoded perfectly with deterministic storage. Randomization cannot improve the average. The same bound holds for an isolated $d$-dimensional quantum memory under the usual probability rule. For the decoding effects $E_i$ in that group, $\sum_i\operatorname{tr}(\rho_i E_i)\le\sum_i\operatorname{tr}(E_i)=d$, and each score is at most one. This assumes no additional shared memory or side information. A single classical encoding attains every stated bound. Take the positions of $(0,5,14,B,A)$ starting at zero modulo $d$. The two triples sharing an answer at the earlier tests occupy consecutive positions. Five symbols suffice forever on these recorded cuts. A three-symbol register falls from certainty at 28 to $3/5$ at 29.

This answers a finite record question in [PC-010417](https://openrsi.foundation/openrsi-physics/commons/p/PC-010417/). The quantum comparison above assumes the measurement rule. It does not determine the treatment of incompatible observables or derive quantum probabilities. For [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) the example tests which records must accompany a change of clock. These are different preparations with some coincident reports. A transformation for all quantum clocks remains open.

## Why the duration answers separate

Use the [intake comparison](README.md) between the 162 readers already occupied at the cut. In each signed book close a run of receipts at its final entry. Match the next one to three consecutive issues to the closes containing their deliveries. These are the issues of the first service following the receiving run, up to the next receipt. On such a payment from $u$ to $v$, suppose the receiving close is later than the sending close by $d_{uv}>0$ in comparable units. Require strict local and payment order. **Each purchase gets its own dates, units and prices.** No assumption prices the individual flights.

Write $R_{uv}=d_{uv}+d_{vu}$, $R=R_{0,5}$ and $[p,q]_v$ for a duration on $v$ between the indicated closes. In each case the equations give $D=R$. On B they give
$$
 G+[161,162]_3=37D,\qquad
 G-[25,26]_1-[32,33]_2=34D .
$$
Both bounds are strict by local order. The four other purchases give the equalities in the table. Hence a calibration depending just on the four identical signed books cannot give the duration answers, even allowing an arbitrary change of unit and origin per purchase. A history containing the earlier comparison can distinguish all five. The comparison leaves B's exact value undetermined.

**A small proof to check.** Each row of [the signed sums](sums.json.gz) is $(w,u,i,v,j)$. Match the payment from the service following $u[i]$ into the intake ending at $v[j]$. Take $w$ times the difference of those dates. The weights on each directed contact add to zero. Collecting coefficients at the individual closes leaves the stated relation multiplied by the listed positive denominator. The two sums called B and lower give the two equalities above. A numerical linear program found sparse combinations by minimizing the sum of absolute coefficients. [The check](readings.py) uses only the records and integer arithmetic. The same six combinations pass on the other priority.

**Tolerance.** Suppose the directed delays on any one contact in that purchase span at most $D/3000$. Subtract the midpoint of that contact's range. Its constant part still cancels. The sum of absolute weights divided by the denominator is below 2600 for every combination. Each equation therefore misses by less than $13D/30$. Even the answers 27 and 28 stay disjoint. This is a sufficient tolerance on the assumed durations. The signed books have no independent reading of that spread.

## Which gaps at 0 and 5 follow in one purchase?

For each purchase separately, assign each close the sum of signed delays on a path from a component origin. Other paths joining the same ends give homogeneous linear equations. [Eliminate their coefficients exactly](compare.py). On the eight original and moved purchases at both priorities the result differs from the [earlier 818 count](README.md), which transferred directed prices.

* **814 of 826** successive gaps at 0 and 5 follow in units of the local purchase's $R$.
* **Eight** on A or B change with $Z=R_{110,83}-R$. At 0 the gap 231–232 is $20R+Z$. At 5 it is $30R+Z$ on 257–258 for A and 256–257 for B. Read $R+Z$ directly at 110 between 29 and 30.
* **Four** on B change with $S=R_{1,4}+R_{2,11}-2R$. The gaps 229–230 at 0 and 253–254 at 5 are $8R+S$ and $11R+S$. The same B gives $G=36R+S$. Thus 110 alone could fix all exceptions on each moved purchase by supplying the duration ratios to $D$ of the gaps 28–29 and 29–30.

**Controls.** Set all delays to 10,000. On A or B add one on 83 to 114 and subtract one on 110 to 83, or reverse both signs. This moves $Z$ while leaving $S$ fixed. On B instead add one on 2 to 11 and subtract one each on 41 to 22 and 43 to 24, or reverse all three. This moves $S$ while leaving $Z$ fixed. The [strict fits](read.py) check all individual orders. Both directions of ambiguity survive without a change to the books. The extra purchases at 5 and 14 each force $Z=0$ internally. Transferring that equality to A and B would be a further premise. Even agreement of a complete signed book does not suffice to transfer every duration ratio, as $G/D$ shows.

**[Can a fixed sum of delivered counts give these observers a clock?](three/README.md)** Three shorter returns through 79 already test the idea on the same five purchases. Under repeatable intake delays even the best fit with all counts misses one of the three by at least one eleventh.

## Reproduce

From this directory run `python3 -IBS read.py`, `python3 -IBS compare.py` and `python3 -IBS readings.py`. With NumPy and a C compiler, run `python3 -IB prehistory.py`, `python3 -IB acquire.py` and `python3 -IB marks.py`. Each acquisition compares against the existing archive by default.

For OW-26 and OW-27 these are comparisons of delivered marks and conditional durations. The measurements select records that a consistent calibration must respect. They leave the physical clock conversion, propagation law and geometric interpretation open.
