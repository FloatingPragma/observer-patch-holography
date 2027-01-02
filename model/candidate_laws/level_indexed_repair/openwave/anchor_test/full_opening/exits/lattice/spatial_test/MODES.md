# Two directions predict three later readings

**2a and 2b · OW-03 and OW-30.** Given just the seven counts each at 5 and 11, can we tell what 2 and 4 will record using a different payer as their clock? On [opening 1744](RETURN_PHASE.md), the same two directions predict all three later count sequences on **532 of 532** records with two grants at 32. A divisibility test on the inputs alone rejects **all 96** weaker controls before opening the other books.

## What is measured

Keep the [same preparations and local gap convention](RETURN_PHASE.md). In block $n=15+k$, each observer marks receipts $7n+1$ through $7n+8$ from its clock payer. Date every receipt by the number of issues already made locally. Include the opening date of each gap and exclude its closing date. Count the indicated receipts, then subtract the same seven counts on the ordinary blank at $n=15$ with reserves 300 each.

| Role | Observer | Clock payer | Count payments from |
|---|---:|---:|---:|
| Input $L$ | 5 | 0 | 8 |
| Input $R$ | 11 | 0 | 14 |
| Forecast $U$ | 2 | 1 | 7 |
| Forecast $V$ | 5 | 0 | 16 |
| Forecast $W$ | 4 | 1 | 17 |

The [archive](README.md) informed the choice of readers and windows. This is a retrospective forecast with withheld target counts. The calibration uses the blank and the two single donors admitted at threshold 12 separately under ordinary priority with 300 each. The activated channel on A is $U=d_5$ and on B is $V=d_1$, where $d_i$ means +1 at $i$ and −1 at the next gap modulo seven. The two pilots fix the shifts and the response at 4. The forecast uses neither donor label nor grant count.

## Inverting the readings

Use cyclic indices, with each difference sequence summing to zero. The pilot relations are

$$
L_j=U_{j+2}+V_{j+3},\qquad R_j=U_{j-1}+V_{j-1},\qquad W_j=V_j+V_{j-3}.
$$

Subtract to get $V_{j+1}-V_j=L_{j-2}-R_{j+1}$. Form the seven partial sums starting at zero, subtract their mean, then take $U_j=R_{j+1}-V_j$. Thus **any** two zero-sum inputs fit over the reals. The test is whether this predicts actual counts elsewhere.

A stronger check comes first. Let $m=\sum_{j=0}^6 j(L_j-R_j)\pmod 7$. Rotating either input leaves $m$ unchanged because each sums to zero. Multiplying the difference equation by $j$ and summing gives $m=7V_0$ modulo seven, since $\sum V_j=0$. All $V_j$ differ by integers. Thus all three predictions are integral exactly when $m=0$. The residue is 0 on all 532 main records, 1 on all 48 one-grant controls and 2 on all 48 zero-grant controls. Each of the three sequences fails on every control. This tests the zero-mean split in the stated calibration.

## When it works

| Target block | $n$ | $n+1$ | $n+2$ | $n+3$ | $n+4$ |
|---|---:|---:|---:|---:|---:|
| All 21 counts correct, out of 532 | 496 | 528 | 532 | 532 | 492 |

At $n+3$ a chain of matched payments and local order leads from **each** input closing to before the issue starting **each** target window. No extra message was sent. This block includes 294 paired trials, 110 of each single and 18 blanks, with repeated preparations and both priorities. The 40 misses at $n+4$ are all at $V$. The count rule has a finite window.

## Which dynamics fit?

Write $F_j=U_{j+2}$ and $G_j=V_{j+3}$. Then $Y(x,j)=F_{j-x}+G_{j+x}$ gives $L,R$ at $x=0,3$ and obeys

$$
Y(x,j+1)+Y(x,j-1)=Y(x+1,j)+Y(x-1,j).
$$

The two component arrays shift in opposite directions, preserving the sum of their squared norms. Reversing the shifts recovers the previous arrays. Reflecting both inputs by $X_j\mapsto-X_{2-j}$ exchanges the channels as $(U_j,V_j)\mapsto(-V_{-j},-U_{-j})$. This exchanges the two single-source trials. The coordinate $x$ is an index of phase. The other readings sample components and their sums, with no independent length assigned to $x$.

Uniform sampling over the seven origins gives stationary correlations over the repeated blocks. For each active $U$ or $V$, use the actual continuation from $n+2$ into $n+3$. The signed correlation sums at lags 0, 1 and 2 are **2, −1, 0**. Their determinant is −1. For any stationary reversible Markov diffusion with this reading a function of the current state and a fixed step, the self-adjoint transition $T$ requires $C_1^2\le C_0 C_2$ by Cauchy–Schwarz on $f,Tf$. This rules out that whole class even with hidden states, for the stated phase ensemble.

**Check without a phase-dependent subtraction.** For the raw counts centred only by $4/7$, multiply the three covariances by 49. At 5 and 4 the result changes from $(12,-9,5)$ to $(12,-2,-9)$ when B is present. At 2 the result is always $(12,-9,5)$ because A rotates the raw blank by two places. Thus two observers can detect B without a shared origin. Reading A at 2 needs the alignment. The determinants are negative **even on blank**. This excludes the stated diffusion for the counting apparatus itself and gives no evidence of a free particle. Path-dependent counters and driven classical routing remain possible.

This reversible wave fit fixes phase shifts modulo seven on two payer clocks sharing a supply. Energy inference would require an independently timed, freely recurring mode, a justified frequency branch and an energy calibration tested on another mode. A massive dispersion test also needs an independent wavelength. The [Euclidean transfer test](RETURN_PHASE.md#correlations-and-their-limit) fails here.

Run `python3 -IBS modes.py` here for the [exact checks](modes.py).
