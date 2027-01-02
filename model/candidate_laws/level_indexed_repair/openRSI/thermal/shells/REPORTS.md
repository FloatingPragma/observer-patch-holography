# How many reports matter when the delays can vary?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At 40 the signed book and all marks from 19 are identical across four placements. With exactly fixed delays 40 needs four possible messages to assign compatible dates. With any positive slack and arbitrarily small receipt gaps no extra message is needed. A finite energy ceiling at 19 changes both conclusions into a single test with **two sharp thresholds**.

[Payments and exact delays](BOTH.md) · [Balanced recurrence](WARNING.md) · [Local instrument at 19](TRIT.md) · [Exact checks](reports.py)

## The comparison

Use command one, zero shift and route, thresholds 113 and 118. Give the same $N=60,80,100,\ldots$ units to a left donor, 3 or 21, and a right donor, 10 or 38, in a joint purchase after clearance. Fix either priority. The stations reconstruct dates after this exposure. Each date sequence must strictly increase and respect the order of signed payments. Use fixed positive affine translations to 40's units. A deterministic choice by 40 may use its whole book and one placement report, with no other side information. Count the minimum number of possible reports across the four trials. A single possible report conveys no information. This counts the information needed to **choose dates**, without assuming a new physical message channel.

As in [the two-end comparison](BOTH.md), write $a_i,b_j$ for dates at 19 and 40. For $j=1,4,7,\ldots$ let $d_j$ indicate whether the advance of mark $j$ from 40 at 19 is one receipt late. It first arrives at $j+1+d_j$. In the other direction mark $j+1$ first arrives at $j+3$, whenever present. We have $d_1=0$. Starting at $j=4$ the four words repeat.

| Donors | 3 and 10 | 3 and 38 | 21 and 10 | 21 and 38 |
|---|---|---|---|---|
| Word | 0101 | 1010 | 1100 | 0000 |

Let $U_j=b_{j+3}-a_{j+1}$ and $V_j=a_{j+1+d_j}-b_j$ be the two total delays, including handling. Use every fresh advance in its direction, including a last unmatched leg. Require the sum of their ranges to be at most $B$ in 40's units. Each trial can have different delay centres.

**A detector at 19.** At receipt $j+1$, the intervening issue and receipt $j+2$, read the following three labels. The first receipt follows a payment to a collector. The issue pays 8. The next receipt follows that issue. The current and previous signed postings suffice, independent of the carried marks. This detector differs from [the freshness test](TRIT.md). It does not see the placement bit.

Require these answers with certainty from the same passive measurement on separately stopped copies throughout a trial. Include timing, memory, control and power in a time-independent generator bounded below. No index, date or label is supplied to the measurement. Require a common positive upper bound $E$ on the mean excitation in energy units conjugate to 40's duration. Preparations may differ. A gain multiplying durations divides the corresponding energy. Set

```math
 h=\frac{2\pi\hbar}{3E}.
```

Three distinct answers give three mutually orthogonal samples. For equal spacing the [finite clock bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives a duration at least $2h$ across them. An unequal split [costs more](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split). Thus $s_j=a_{j+2}-a_{j+1}\ge2h$. A separately established bound on the same spacing also suffices for the necessity proof.

## The exact number

| Delay allowance | $0\le B<h$ | $h\le B<2h$ | $2h\le B$ |
|---|---:|---:|---:|
| Possible reports needed at 40 | 4 | 3 | 1 |

The gap $G_j=b_{j+3}-b_j$ is $U_j+V_j-d_j s_j$. Hence in any trial a zero has a gap at least $2h-B$ larger than any one. The sum of the two widths bounds the difference in delay sums. For $B<2h$ no two of the three words containing ones can share dates at 40. Within the first four bits each pair has a zero opposite a one **in both orders**, forcing opposite strict inequalities for the same two gaps. All four gaps exist even at $N=60$.

The all-zero word has gap range at most $B$. If $B<h$ then $2h-B>B$, so it too needs a separate report. This last argument uses a common unit for both bounds.

## Constructions at the boundaries

From now on give times in units of h. Set $a_1=b_1=0$. For each block choose $G_j$, a start $p_j=a_{j+1}$ and a spacing $z$. Give the three stops at 19 dates $p_j,p_j+z,p_j+2z$. Put $a_{j+3}=p_j+2z+1$ and divide the gap $G_j$ at 40 into three equal parts. Continue the formulas through the last block, dropping fictitious entries past each book.

**Four reports at zero width.** In each placement take

```math
 G_j=24-4d_j,\qquad p_j=b_j+12-4d_j,\qquad z=2.
```

Both delays equal 12. All designated stops lie on a grid of step two. Choose a Fourier clock with more levels than grid steps from the first to last stop. Assign the required label at each occupied step. Its mean excitation is below $\pi\hbar/(2h)<E$.

**Three reports at width one.** Retain the preceding construction for 0101 and 1100. Let 1010 and 0000 share one report. Write $e_j=0,1,0,1,\ldots$ starting at $j=1$, so $e_j=d_j$ on 1010 including the first comparison. Give 40 the same gaps $G_j=8-e_j$ in both trials.

| Word | $p_j$ | $z$ | $U_j$ | $V_j$ |
|---|---|---:|---|---|
| 1010 | $b_j+4-2e_j$ | 1 | $4+e_j$ | 4 |
| 0000 | $b_j+4-e_j/2$ | $5/2$ | $4-e_j/2$ | $4-e_j/2$ |

On the first line the starts advance alternately by 6 and 9. On the second they advance by $15/2$. Each difference is a multiple of $3z$, so a three-level clock suffices in either case.

**One possible report at width two.** In every placement take $G_j=9$, $p_j=b_j+4$ and $z=1$. Now $U_j=5$ and $V_j=4+2d_j$. The same three-level clock works throughout.

In all three constructions the next start follows the free receipt strictly. The dated issue to 8 also precedes the first arrival of the corresponding mark at 40, since $U_j>z$. The first advance in the opposite direction enters at the indicated receipt. These comparisons suffice for the full causal order. All paths leaving 19 for 40 go through the indicated issues to 8. Any path entering 19 passes through a receipt. Thus the latest marks give the strongest cross-book inequalities, and undated events can be inserted in order. In particular the widths apply to the full books, without ignoring handling.

A three-level clock of step $zh$ uses equal amplitudes at excitations $2\pi\hbar k/(3zh)$ for $k=0,1,2$. At each step the three translates cycle through an orthonormal basis. Measuring that basis reads the three labels and costs $E/z$. The longer clock uses the same construction with its own number of levels. A single generator and detector may use orthogonal sectors with a common ground energy for the different preparations. These are realizations of the stated sampling task. Generating the remaining payment dynamics autonomously is a further requirement.

## Checks and limits

Run `python3 -IBS reports.py` here. The replay checks the distinguishing marks, detector labels, widths, all date comparisons in the eight books and the clock residues at 60, 80, 1,820 and 3,120 units per donor under both priorities. The recurrence extends the formulas to all balanced purchases specified above.

This result assumes exact signed labels. The width allowance concerns delays. Mistakes in the answers require a different bound. No measured excitation ceiling follows from the archive. In its absence $h$ can shrink without limit and any fixed positive width allowance eventually permits one common choice at 40.
