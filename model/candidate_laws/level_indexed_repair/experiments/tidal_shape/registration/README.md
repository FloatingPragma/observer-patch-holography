# How much waiting could restore both comparisons at 23?

**2b · OW-27 · Bounded Level 202 opening 1486.** Observer 23 compares payments from 40 with its returns from 38 at two specified intakes. The [matched-book audit](../../../openRSI/clock/returns/UNEQUAL.md) identifies them on all 496 pairs of opposite priorities. The local indices differ by four sponsor payments. Under the audit's interpretation of both reversals as ties, at least one comparison needs a positive timing correction. Here is a lower bound on that correction for any fixed candidate calibration.

## Scope

Keep the first comparison at 8, the restrictions derived from the earlier ties, the zero advances at 8 and 40, and the handling branches on both paths. Use the audit's half-period $L$, period $P=2L$, positive linear tail slope $b$ and exponential coordinate $Y$ proportional to $\exp(bS)$ in which flight adds its phase increment. These are parameters of a proposed description of the observers' books. The two nominal coordinates of the registrations at 23 obey $0<X_1<X_2$ and $X_2/X_1=\exp(4bP)$.

Allow the proper waits on the paths to vary, conditional on retaining these starting events, branches, increments and the linear tail. This includes varying just the final two registration delays. Let $E$ be the larger, across the two comparisons, of the sum of absolute departures from the nominal proper waits on both paths. An upper bound on such departures below the following floor would exclude that account.

## A floor independent of the last direction

Use $p=d_{23,38}$, $q=d_{21,38}$, $T=2(p+q)$, and let $B$ be the direct flight increment from 40. The uncorrected worker and direct endpoints for either nominal $X$ are
$$
 Y_W=e^{-bT}X+W,\quad W=2[p+q e^{b(L-q)}]e^{b\rho_{38,23}},\qquad
 Y_D=e^{-bB}X+D,\quad D=B e^{b\rho_{40,23}}.
$$
The worker increments are $0,2q,2p$. A proper wait multiplies $Y$ by its exponential, so only the $2q$ term receives the intermediate multiplier. These formulas compare uncorrected paths even when they fail to tie.

Put $C=e^{b(L+2P)}/b$ and $G=T e^{b\rho_{38,23}}(1-e^{-bq})$. Then
$$
 \boxed{\quad E\ \ge\ \frac1b\ln\left(1+
 \frac{G(X_2-X_1)}{(X_2+C)Y_W(X_1)+(X_1+C)Y_W(X_2)}\right)>0.\quad}
$$

Indeed $D\le f(B)$ for $f(x)=x e^{b(L-h_{23}-x/2)}$, since $B\le 2d_{40,23}$. Also $W-f(T)\ge G$ by the half-period sum at 23. On $x\ge0$, $|f'|\le e^{bL}$. Both $B,T$ lie in $[0,2P]$, so the mean value theorem gives
$$
 G\le |W-D| + C |e^{-bT}-e^{-bB}|.
$$
Writing $r_i=Y_W(X_i)-Y_D(X_i)$ and eliminating the affine slope and intercept gives
$$
 G(X_2-X_1)\le (X_2+C)|r_1|+(X_1+C)|r_2|.
$$
A flight is nonexpanding in $S$, since adding $\delta\ge0$ to $Y$ multiplies the derivative in $S$ by $Y/(Y+\delta)\le1$. A proper wait translates $S$. If the corrected endpoints coincide, $|\ln(Y_W/Y_D)|\le bE$ at that comparison. Thus $|r_i|\le (e^{bE}-1)Y_W(X_i)$, proving the claim.

The books alone give no positive numerical lower bound by this method. As $q$ approaches zero the floor can vanish. With $q=0$, $B=2p$ and $d_{40,23}=p$, both affine maps agree exactly. The next independent reading would constrain the size of $q$ and the allowed variation of waiting on these same paths. Changes that invalidate the earlier ties or switch a response to recovery need their own test.

Run `python3 -IBS bound.py` for the receipt replay and 135 positive-length and three zero-length algebra controls. The numerical cases are supplied checks of the inequality, separate from the 496 recorded comparisons.
