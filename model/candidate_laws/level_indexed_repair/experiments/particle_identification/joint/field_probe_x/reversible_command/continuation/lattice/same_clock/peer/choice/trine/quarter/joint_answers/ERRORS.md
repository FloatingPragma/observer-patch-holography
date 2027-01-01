# How much error would a larger visibility require?

Use the [single-release comparison](PLAN.md). Every trial returns signs A and B. On each input require their means to be within $\epsilon$ of the separate Z and M means multiplied by the same $\lambda$, with $0\le\lambda\le1$. This is the largest allowed error **in a signed mean**. The corresponding error in a positive fraction is $\epsilon/2$.

The following maxima allow an independent choice of setting, including a fixed census applied equally to each ticket. They use both signs of every listed preparation.

| Tested preparations | Largest visibility |
|---|---|
| Five sharp pairs Z, L, R, M, N | $\min(1,\;2/3+10\epsilon/9)$ |
| Those five plus [slow2 and slow3](../../../../two_returns/orbit/source/DETECTOR.md) | $\min(1,\;1/2+8\epsilon/5,\;(7+19\epsilon)/13)$ |

For example, claiming full visibility requires a positive fraction error allowance of at least **3/20** on the five pairs and **3/19** on the extended panel. These are finite approximation errors. The counts carry no sampling error.

## Upper bounds

Write $A_i$ for half the difference of the A means on the positive and negative poles of preparation $i$, and similarly for B. Each half-difference also has error at most $\epsilon$. Use $H_2,H_3$ for slow2 and slow3. Consider three scores.

| Score | Exact target | Largest possible score | Error allowance |
|---|---:|---:|---:|
| $4A_Z-A_N+4B_M-B_N$ | $9\lambda$ | 6 | $10\epsilon$ |
| $2A_Z-A_{H_3}-5A_{H_2}+4B_M-4B_{H_2}$ | $10\lambda$ | 5 | $16\epsilon$ |
| $3A_Z-6A_{H_2}+6B_M-4B_{H_2}$ | $13\lambda$ | 7 | $19\epsilon$ |

To verify the first line, take the column of product means at the Z setting. Reporting its product gives $4(1)-(-1/2)=9/2$ for the A part. Reversing the product gives $-4(-1/2)+(-1/2)=3/2$ for the B part. Their sum is six.

The [exterior access proof](../PROOF.md#what-can-reach-the-readers) bounds all other protocols too. Conditional on two earlier signs and any independent choices, the last binary answer can convey only one product. Either output can copy it, reverse it or be constant. A constant has zero half-difference. All paths have preparation-independent weights because each orientation is counted equally. Thus a score cannot exceed its largest value on any one column and output pair. The [exact checker](robust.py) enumerates all eight columns and nine choices of coefficients per column. Summing the absolute score coefficients gives the last column above. Subtract the error allowance from each target before applying its bound.

## Protocols attaining the limits

Each count gives one use of a setting per ticket. A sign pair tells how to return its product $c$. For example Z(+−) returns $(c,-c)$. D is setting 3. Keep every trial.

| Five sharp pairs | Visibility | Z(+−) | M(−+) | N(−−) |
|---|---:|---:|---:|---:|
| $\epsilon=0$ | 2/3 | 1 | 1 | 1 |
| $\epsilon=3/10$ | 1 | 2 | 2 | 1 |

| Extended panel | Visibility | Z(+−) | D(−−) | M(−+) | M(++) | N(−−) |
|---|---:|---:|---:|---:|---:|---:|
| $\epsilon=0$ | 1/2 | 1 | 1 | 1 | 0 | 1 |
| $\epsilon=5/18$ | 17/18 | 14 | 0 | 11 | 1 | 10 |
| $\epsilon=6/19$ | 1 | 16 | 0 | 13 | 1 | 8 |

The checker divides each row by its total and computes the largest error over both signs and both outputs. Adjacent rows attain the same linear bound at their endpoints. Mixing the two normalized schedules in the required proportion attains every intermediate point. Rational proportions permit a finite census. Larger allowances keep the last schedule. The proof concerns only these inputs and the stated access boundary. It does not derive a source of independent choices.
