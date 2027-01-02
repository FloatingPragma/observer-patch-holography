# How uneven must the local receipt gaps be?

**2b · OPH-09, OW-26 and OW-27.** On the grant from 81, at least one observer must have two intervals between successive receipts whose durations differ by a factor greater than **6.1497273300** if the observers translate their readings into a single increasing time coordinate with one scale per observer. This follows from the order of the signed tickets alone. The bound applies to the largest spread among the readers.

[One-grant preparations](RADAR.md) · [Three launches](TURNS.md) · [Timing at 52](BALANCE.md) · [Exact check](spread.py)

Use level-indexed repair v0.1, bounded Level 202, seed 1477. Compare opening A, its routed replacement C and the redistributed source B. Launch one unit on a fresh copy before the alternating grants at 7 and 20. Match every issue to its receipt along the path ending at 118. Use only intervals between successive receipts of the same observer within the grant. The initial issue is outside this list.

For each observer divide its longest such gap by its shortest. Let $K$ bound these ratios at all observers in **one** run. Allow separate origins and positive scales at every observer and on every launch. For each path, strictly increasing dates with this bound exist **exactly when** $K>\rho$. The same exact threshold holds on A, B and C for each launcher. The table brackets its value.

| Launcher | Lower bound on $\rho$ | Upper bound on $\rho$ |
|---|---:|---:|
| 81 | 6.1497273300 | 6.1497273301 |
| 33 | 4.4919106196 | 4.4919106197 |
| 52 | 3.8752324838 | 3.8752324839 |

The comparison tests a clock calibration. The observed counts still advance by one. A nonlinear conversion of each clock can change its gap ratios. The paths impose no absolute duration, division between handling and travel, or gravitational interpretation.

## Six receipts already exclude equal ticks

Write $u_i$ for observer $u$'s receipt at credit $i$. Every path gives

$$
35_{37}<56_{23}<56_{24}<35_{38}<35_{39}<56_{25}.
$$

The first displayed gap at 35 strictly contains the first displayed gap at 56. The second displayed gap at 56 strictly contains the second at 35. Multiplying the first-to-second ratio at 35 by the second-to-first ratio at 56 therefore gives a number greater than one. Each observer can measure its own ratio without comparing units. Equal ticks on both clocks would give one.

## Which readings change with the source?

On **every** launch B replaces the passage $35\to18\to9\to18\to7\to16\to7\to18\to35$ in A by $35\to18\to35$. This removes six transfers. All the gaps needed to force the full threshold retain their endpoints and relative order. The following are the readers and credit ranges used by the lower bound. A dash means the certificate does not use that reader.

| Reader | From 81 | From 33 | From 52 |
|---|---|---|---|
| 35 | 38–40 | 37–39 | 37–40 |
| 37 | 15–17 | 15–17 | 15–17 |
| 52 | 35–37 | 35–38 | — |
| 56 | 22–25 | 22–24 | 22–24 |
| 58 | 6–8 | 6–8 | 6–8 |
| 79 | 20–22 | — | — |
| 83 | 13–16 | 13–16 | 13–16 |
| 87 | 2–4 | 2–4 | 2–4 |
| 108 | 16–19 | — | — |
| 110 | 12–15 | — | — |

The replay checks that the same lower-bound matrix works in both openings and tests every reader again on each shorter path. Hence **the change in the full threshold is exactly zero**. For two launches with independent calibrations the required common ceiling is the larger of the two thresholds, also unchanged.

### A smaller test at 16, 52 and 54

On the launch from 81, impose the ceiling only at these three observers. In A and C their order is

$$
52_{35}<16_{82}<52_{36}<52_{37}<54_{38}<16_{83}<16_{84}<54_{39}<54_{40}<52_{38}.
$$

In B the same list loses $16_{82}$. That receipt already occurred before the launch. Let $a,b$ be the two gaps at 16 in A, $d,e$ the last two gaps at 52 and $f,g$ the two gaps at 54. Then $a>d$, $e>f+g$ and $f>b$. In units comparable on this path,

$$
Kb\ge a>d\ge e/K>(f+g)/K\ge f(K+1)/K^2>b(K+1)/K^2.
$$

Thus $K^3>K+1$. This is sharp. For $x>1$ with $x^3=x+1$, put dates

$$
(-x,0,0,x,x,x,x+1,x+1,x+1+1/x,x+1+1/x)
$$

on the displayed list. Each reader's spread is $x$. Break ties by adding a sufficiently small positive multiple of the position in the list. For any ceiling above $x$ the perturbed dates meet it. The replay checks a rational example below 1.3247179573.

In B, dates $(0,10,20,21,22,23,24,27,30)$ on the shorter list give spread one at all three readers. Unconstrained receipts can be inserted strictly between these dates. Thus this subset changes from requiring $K>1.3247179572\ldots$ to allowing $K=1$. **The measurement window changes.** Restrict both arms to the nine common readings and the same equal-gap construction works in either. No change of elapsed time for a pair of shared endpoints follows from this comparison.

## The exact threshold from the whole path

Each row of `ROWS` in the [check](spread.py) selects two gaps $S_i,L_i$ of the same reader. Gap 1 runs from that reader's first to second receipt within the grant. Inside $L_i$ take disjoint selected gaps $S_j$ in order of latest start, skipping any that overlap one already taken. Put $M_{ij}=1$ for those taken and zero otherwise. The replay checks that every row leaves at least one step uncovered.

Write $s_i$ for the duration of $S_i$. Then $(Ms)_i<|L_i|\le K s_i$. Define

$$
\rho=\inf_{v>0}\max_i (Mv)_i/v_i.
$$

Thus $K>\rho$. To see why the same number suffices, first note that $P=M^{40}$ has all entries positive, as checked by integer multiplication. Normalize a minimizing sequence to sum one and take a convergent subsequence. Its limit $v$ satisfies $Mv\le\rho v$. Since $0<Pv\le\rho^{40}v$, all coordinates of $v$ are positive. If any inequality in $Mv\le\rho v$ were strict, multiplication by $P$ would make every inequality strict, contradicting the infimum at $Pv$. Hence $Mv=\rho v$.

## A witness for every larger bound

For a column $z$ of $P$, every $(Mz)_i/z_i$ lies strictly between the displayed endpoints. These bounds pass to $v$ because $v=Pv/\rho^{40}$ is a positive combination of the columns.

A slot is the interval between two successive receipts along the full path. Start all slots at zero. In row order assign the remaining duration of $S_i$ to the slots listed after the first three numbers in that row, divided equally. Subtract what earlier rows already assigned inside $S_i$ before dividing. This construction is linear in the prescribed durations.

The check applies it to every column $z$ using exact fractions. All slot lengths are nonnegative. The selected gaps have lengths $z_i$ and $(Mz)_i$. At each reader with at least two gaps, all gaps are positive and every ordered ratio outside the selected comparisons is strictly below the lower endpoint. These linear equalities and inequalities pass to the combination giving $v$. The resulting assignment has spread $\rho$, with possible ties between successive receipts along the path.

For any $K>\rho$, add a sufficiently small positive duration to every slot. Order becomes strict and all the finitely many ratios remain below $K$ by continuity. A reader with just one gap now has spread one. The replay also constructs explicit rational witnesses for the displayed upper bounds by adding one unit to every slot of each unnormalized column assignment.

For B, merge the slots across the six deleted visits and split each row's remaining duration equally among its distinct surviving slot positions. The check verifies the same equalities and inequalities on this assignment.

Run `python3 -IBS spread.py` beside `radar.py`. The check reads the archived signed books through that reader. It needs no numerical solver.
