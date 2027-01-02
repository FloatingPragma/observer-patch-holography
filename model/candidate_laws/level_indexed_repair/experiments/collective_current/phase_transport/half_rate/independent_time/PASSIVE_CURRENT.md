# Seven loops on three local clocks

**2a and 2b · OW-03 and OW-30 · Level-indexed repair v0.1, [passive releases](PASSIVE.md).** Two delivered bits let 65248 predict a seven-loop signal that its signed contacts alone cannot distinguish. The same signal has a different spatial pattern when observers use different receipt histories to collect the currents. The common sign alternates. Squaring leaves a constant on each opening.

## What 65248 can tell 65157

Use the 96 six-unit preparations on each bounded Level 202 panel. There are no purchases after release. At 65248 check for mark 64772 on the second payment from 65161, and mark 64768 on the third. Subtract the first answer from the second. At 65157 check for 65266 and 65268 on payments two and three from 65180, subtracting the second answer from the first. Both get the same $x$. It is zero 91 times, +1 twice and −1 three times. Remove the payloads and 65248's signed book through payment **eleven** from 65161, including the rest of that intake, is identical on all 96 openings.

For each clock below, close intake $k$ at the last arrival in the group containing the payer's $k$th payment. Pool the signed books to trace earlier local contacts and the matched issues behind each receipt. Match by payer, recipient and ordinal, checking the payload. Count issues newly in this past between closures $k$ and $k+1$. For each oriented hexagon take issues along its edges minus those in reverse. The [checker](passive_current.py) lists the central loop first, then its six neighbours. They share 24 sites.

For $k=4$ through $10$ the vector equals **$(-1)^k x$ times the row below**.

| Reader | Payer | Central | Six neighbours | Sum of squares for nonzero $x$ |
|---|---|---:|---|---:|
| 65180 | 65157 | 0 | 1, 0, 0, 0, −1, −1 | 3 |
| 65248 | 65161 | 1 | 0, 1, −1, 0, 0, 1 | 4 |
| 65157 | 65180 | 0 | −2, −1, 0, 0, −1, 1 | 7 |

The central loop alone would say quiet to 65180 and alternating to 65248. A comparison between observers retains the choice of past. Matching interval numbers is an experimental convention. The decision at 65157 lies in the past of 65180's third closure and 65248's fifth or sixth. From closure six on, all three histories already include it. This checks contact order. The complete books need to be compared separately.

These rules were found on the archive. For either priority on either bounded mounting they work on every opening. At $k=11$ the three rows miss on **28, 73 and 0** openings respectively. On the complete Level 5 control the first misses occur at $k=6$ on **27, 73 and 0** openings. Expanding the traced panel to all 166 sites preserves these checks.

## Does a positive transfer predict the next correlation?

Let $X$ be the first neighbour's circulation at 65180. Across openings its mean changes from $-1/96$ to $1/96$ in one interval. To test a stationary reading, weight the two actual starts 4 and 5 equally for each opening. The five-entry word distribution agrees with that for starts 5 and 6 and with its reversal. This weighting is supplied.

Write $r=5/96$. Using lags zero and one to fit a single correlation ratio predicts the withheld lags 2 through 4 exactly. For $X$ the correlations are $r,-r,r,-r,r$. For $X^2$ all five equal $r$. Both two-by-two Hankel determinants vanish. For a nonnegative one-step transfer the reflection matrix of 1 and the reading at consecutive instants must also be positive. Its determinant is **$-r$** for $X$ and **$r(1-r)$** for the square.

This excludes any varying instantaneous scalar of the joint pattern from a nonnegative self-adjoint contraction on this comparison. Every pattern repeats after two intervals, giving $C_2=C_0$ for any such scalar. Positivity and contraction require $C_0\ge C_1\ge C_2$, forcing zero mean squared change. The square passes by retaining only the opening class.

The sign obeys the undamped discrete oscillator recurrence $X_{k+2}+2X_{k+1}+X_k=0$. A positive diffusion transfer fails at lag one. A deterministic swap of two phases fits just as well as the oscillator. This identifies no propagating wave, particle energy or conversion to proper seconds.

Run `python3 -IBS passive_current.py` here and repeat with `--wide` for the 166-site comparison. Both use the existing [settled books](passive.json.gz).
