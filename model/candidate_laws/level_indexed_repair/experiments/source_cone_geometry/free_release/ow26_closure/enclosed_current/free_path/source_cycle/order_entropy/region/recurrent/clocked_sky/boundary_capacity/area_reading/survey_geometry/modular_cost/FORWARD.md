# Observer 0 can read the common turn count

**2a and 2b · OPH-15 and OW-26.** On receiving a payment, observer 0 asks whether its next issue goes to the **successor** of the paying leaf in its door cycle $33,7,65$. This one local count explains why two [signed area](VOLUME.md) coefficients differed. It also predicts the entropy slope on a larger family. It needs two shared work counts in addition to readings from the individual books. For predicting that slope from means of rational scores, two shared counts are necessary.

On two matched comparisons the extra signed turns total six and nine respectively. Both give three extra forward turns and the same first-order entropy change. Even the complete directed work table agrees between them. The difference is visible at 0 without waiting for any other report.

[Arithmetic and records](forward.py) · [Three double circuits](forward.json.gz) · [An independent change on long paths](LONG_PATHS.md)

[One clock at the source](PULSE.md) selects the matched scores on a new comparison. [Counting successive payments](HISTORY.md) tests what the one-path entropy leaves out.

## An identity for all 51 paths

Use the [four books and payment paths](PATHS.md#which-readings-are-shared) of Level 2, seed 2026, reversed priority. The four homes start with one unit each. Clear each grant through collector 640 before admitting the next. The warm-up is 7,7,33,33,65,65. For one path define these readings.

| Mark | Reading | Who reads it |
|---|---|---|
| $b,n$ | Indicator of a grant at 0, number of issues at 0 | 0 |
| $h,z$ | Indicator of a one-issue path, indicator of one through the second outlet | Each leaf counts its directly funded issues to collection, retaining the outlet |
| $f$ | Number of receipts at 0 followed by payment to the cyclic successor of the sender | 0 |
| $T$ | Number of issues by the terminal leaf on this path | Match the terminal issue back through directed tickets |
| $R$ | Number of issues by the buyer on this path, plus one for a path of length at most two | Match the founding grant and count issues, including repeats |

The first three lines require only local **totals**. For example, 0 can simply mark every adjacent receipt and issue with the required doors. It need not identify which grant caused the receipt. The observers use their own issue order and receipt clocks throughout. Matching a ticket uses the sender, receiver and ordinal on the directed link.

Set
$$
 P=1+h-2z+b-n+T,\qquad Q=1-2h+R-2n .
$$
For every path its [reference multiplicity](PATHS.md#predicting-every-reference-count-from-the-work-survey) is
$$
 \boxed{m=2^P(3/2)^{Q+f}7^z.}
$$
To verify, form the 216 recurrent opening and buyer pairs, group by numbered path and evaluate the right side on each of the 51 groups. The reader compares exact fractions. Equivalently in the [length calculation](LONG_PATHS.md#one-scalar-left-after-the-short-paths), write $u$ for the number of immediate returns to sender at 0. Each of the $n-b$ receipts there produces a forward, backward or returning issue, so
$$
 2f=n-b+s-u
$$
where $s$ is the signed turn sum. Substitute this and the eight-issue identity into the two exponents there. At balance the totals per 216 grants are $P=327,\ Q=99,\ z=63,\ f=72$.

Let $w$ be any probability distribution on the list, $q=m/216$, and $\Delta$ denote changes of means from $q$. For Shannon entropy in nats,
$$
 \Delta H+(\ln2)\Delta P+\ln(3/2)\Delta(Q+f)+(\ln7)\Delta z
 =-D_{\rm KL}(w\Vert q).
$$
Indeed $\Delta H+D_{\rm KL}=-\sum(w-q)\ln q$. There is **no matching assumption** in this identity. At fixed means of $P,Q,z$, balance uniquely maximizes $H+\ln(3/2)\langle f\rangle$ by positivity of relative entropy. This part imposes three scalar comparisons. It does not require matching any entire table. The deficit is exact even with empty bins, and is second order at balance. At fixed $b,n,h,z$ one may match $R,T$ directly. The next experiment also keeps the work volume fixed and shows the coefficient of $f$ is forced.

## Two changes with identical work matrices

Start at next doors 0000. Reverse the grants $0,65$ to $65,0$. The paths, written as issuing homes, change from $0,33$ and $65,0,7$ to $65,0,33$ and $0,7$. They end on first outlets. The next doors after the pair agree. The change turns a backward step into a forward one. Repeat at both cyclic relabellings, preserving the leaf door positions relative to their doors back to 0. Reserve each pair in both orders in a balanced 648-grant circuit. The reader completes the initial purchases to an Euler tour, then tests switching either set of three pairs.

Each period gives 324 ticks at observer 0 and 162 at each leaf. Compare after pooling a [balanced 216-grant block](offsets.json.gz) with each circuit to give 864 grants. The other intervention uses the [864-grant schedules](volume.json.gz) with one $Z_C$ exchange **subtracted** at each leaf in [the pooled experiment](VOLUME.md#why-the-identities-hold). Use the same total exposure for both.

| Intervention | Extra signed turns | Extra returns at 0 | Extra forward turns | Entropy slope per grant toward that arm |
|---|---:|---:|---:|---:|
| Reverse three adjacent pairs | 6 | 0 | 3 | $-3\ln(3/2)/864$ |
| Subtract the three $Z_C$ | 9 | 3 | 3 | $-3\ln(3/2)/864$ |

Both keep $b,n,h,z,R,T$ fixed and give the same issues per home by buyer. To see the latter, use $I,J$ for the successor and predecessor of leaf $C$. The changes in issue counts, with buyers as columns, are
$$
 \sum_C(e_C-e_I)(e_J-e_0)^\top
 =\sum_C(e_0+e_J)(e_I-e_C)^\top.
$$
Expand and shift indices cyclically. The result is antisymmetric with zero hub row and column. Thus all six work ranges and the volume $1/18$ agree with balance while the directed work comparison changes. Both opposite interventions reverse the changes. Mixing with balance gives directions of either sign through it. In these tests each slope refers to the derivative with respect to the mixture fraction at zero. Equal slopes still allow different finite entropy changes.

In reference work units $\bar A=\sqrt3\langle s\rangle/18$. On the first line the coefficient of $\Delta\bar A$ needed for stationarity is $3\sqrt3\ln(3/2)$. On the second it is $2\sqrt3\ln(3/2)$. A single signed-area coefficient fails on the combined menu. The extra returns in the table account for the difference. The forward count works for both. Calling this count a physical area would require an independent boundary calibration.

## Why the two shared counts cannot be reduced to one rational mean

Consider a laboratory with two preparations of 648 grants and a known starting point on each copy. Choose the preparation fairly. In each, the experimenter can mix the balanced setting with either sign of a change. Use the two independent mixture coordinates $t_1,t_2$ in $[-1,1]$, with the sign selecting the arm and absolute value giving its weight. Each arm uses four equiprobable branches. Pool the paths before computing entropy.

* In [the change at fixed work by buyer](OFFSETS.md#both-signs-with-the-same-individual-book-laws) the positive arm loses one short path. The change in the totals $(T,R)$ is $(0,-1)$.
* In [the change with every short bin fixed](LONG_PATHS.md#how-the-leaves-read-the-amplitude) the positive arm loses one eight-issue path. The change is $(-1,0)$.

In each case the opposite arm gives the negative. Each individual home's distribution of **entire books** stays fixed, even conditional on the choice of experiment. So do buyer counts by outlet and issues by buyer. The individual distributions are separate marginals. Joint reports can distinguish the arms. The signed turns and all local terms in the identity stay fixed in mean. Consequently
$$
 \Delta\langle T\rangle=-t_2/1296,\quad
 \Delta\langle R\rangle=-t_1/1296,\qquad
 dH_0=\big(\ln(3/2)\,dt_1+\ln2\,dt_2\big)/1296.
$$
Any single mean of a fixed rational score on numbered paths is affine on this square with rational coefficients. It is constant on some line through balance with nonzero rational direction. The entropy derivative on that line cannot vanish. A rational relation between the two logarithms would give $(3/2)^i 2^j=1$ for integers not both zero, impossible by prime factorization. Thus even with all the stated side information a single such mean cannot determine the slope. Two suffice by the identity. This lower bound concerns means on mixtures. An arbitrary real score containing the logarithms, a code for a finite histogram, or a distribution of joint reports is a different instrument.

Run `python3 -IBS forward.py` here to check the identities, both signs of the matched orders and the independent count variations. Run `python3 -IBS long_paths.py` for the six-bin proof and seven further native banks. Use `-IB` and add `--acquire` to repeat the respective acquisitions. The path readers check local ticket matching before inspecting the laboratory schedules.

**Scope.** These computations establish a shared path entropy comparison on a finite aperture. They leave open what enforces the matched counts for a physical source, whether this is the relevant entropy and how any boundary measurement predicts another observer's clock or range response.
