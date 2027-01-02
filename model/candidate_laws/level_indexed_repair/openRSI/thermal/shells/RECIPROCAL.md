# Two local fringes without a common time unit

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · OW-26/27.** Each of 19 and 40 can run the same two tests in its own laboratory and send the two normalized squared contrasts to the other. The two [proposed clocks](CONTRAST_SWITCH.md) predict opposite pairs, even if the laboratories have different gains and different clock spectra. There is a separate bound on the **sum** that survives drift during most of the experiment.

[Fixed receipt lists and replay](reciprocal.py) · [Records](seven.json.gz) · [Diagnostic errors](DARK_HOLDS.md#what-a-passive-clock-predicts)

## Register the same gates on every row

Use bounded Level 202 opening 1486, command, route and shift zero, thresholds 113 and 118. Count receipts after first clearance in each [seven-grant trial](SEVEN_PLAN.md) of 104 identical purchases without resets. Write $m_i$ for the incoming mark less 122 at 19 or less 121 at 40. The answer at i is one if $m_i\gt m_{i-1}$ and zero otherwise. Gap i runs from receipt i to receipt $i+1$.

| Station | Start s | Diagnostic end | Answers | Mark changes over the three gaps | Last receipt on arm A | Last on arm B |
|---|---:|---:|---|---|---:|---:|
| 19 | 19 | 22 | 0 then 1 | 0, 0, 3 | 451 | 357 |
| 40 | 2 | 5 | 0 then 1 | 0, 0, 3 | 833 | 237 |

After the diagnostic interval the two arms follow a fixed schedule. Arm A is active on 308 gaps with unchanged mark. Arm B is active on 80 gaps with advance three. Store the clock coherently otherwise. To construct the lists use only normal intake rows 1, 2, 4. Starting at gap $s+3$, skip starts whose remainder modulo **any** of the three local period sizes is below eight. This leaves the early bracket at 40 free for a control. Period sizes are 198 at 19 and 150, 147, 144 at 40. Take the earliest required number of gaps of each kind on which all three records agree. Freeze the gap numbers. All gates fall within the first six purchases. The replay checks every selected advance on all seven rows under both intake priorities. The gate controller only counts local receipts. It never consults the mark at the end of an upcoming gap.

## A test independent of either clock formula

Prepare the same internal clock at receipt s. In a separate stopped-copy test compare storage over the diagnostic interval with active evolution over it. Require the **same detector**, given only the clock at the end, to return zero on storage and one on active evolution. This uses storage as a faithful reference for the start. Require both answers on fresh copies of the same preparation. The archived mark bits specify the targets. They cannot establish that this instrument passes.

On interference trials leave the detector out. In channel X activate A over the diagnostic interval. In Y store A instead. Store B over that interval in both channels. Then use the same two lists above and reunite the arms. Keep the clock, handling and all subsequent operations on each arm independent of the channel choice. No external record may reveal the path. Use a [matched nonzero reference](../../clock/VISIBILITY.md#records-and-test) for the external overlap and losses, vary the phase to infer contrast and account for every trial including failures.

**Normalization under drift.** Require the external complex overlap to factor out of the pooled fringe, with the same factor in the nonzero reference. In particular the external overlap can be constant across drift conditions, or independent of the internal responses. Alternatively resolve the drift conditions, normalize within each condition and average the resulting squared contrasts with the same weights in X and Y. In the latter procedure use the same diagnostic error ceiling in each condition.

Write $a_X,a_Y$ for the unit vectors of arm A at reunion and b for the common vector of B, including a purification if necessary. Perfect distinguishability at the diagnostic end gives orthogonality. Any subsequent isometry common to X and Y on A preserves it. Thus even arbitrary subsequent drift, different on the two arms but repeated across the channel comparison, gives

```math
W_X+W_Y=|\langle b,a_X\rangle|^2+|\langle b,a_Y\rangle|^2\le1.
```

Only the two normalized **squared** contrasts enter. With each diagnostic error at most $e\le1/2$, the binary test bounds the absolute inner product by $2\sqrt{e(1-e)}$. The largest eigenvalue of the two-vector Gram matrix is one plus that modulus. If each reported normalized squared contrast has absolute error at most $\eta$, the observed sum is at most $1+2\sqrt{e(1-e)}+2\eta$. At one percent diagnostic error and two percentage points of contrast error the ceiling is below 1.24. A controller that feeds the channel choice to B or conditions the comparison on detection can evade the argument. Match the two channels on the same preparation and tail conditions. When the external overlap factors out, include a common distribution of internal drift in the purification by recording the drift in an auxiliary register and controlling the later isometries by that register.

**A failure of pooled normalization.** A matched reference and a common drift distribution alone can give a false violation. Take three orthonormal vectors $e_1,e_2,e_3$ and $a_X=e_1,a_Y=e_2$. With probability $3/4$ let the external phase factor be $+1$ and $b=(e_1+e_2+e_3)/\sqrt3$. Otherwise take phase factor $-1$ and $b=e_3$. Each pooled signal amplitude is $3/(4\sqrt3)$ and the pooled reference amplitude is $1/2$. Dividing the squared magnitudes gives $3/4$ in each channel and a sum of $3/2$ despite a perfect diagnostic. Normalizing within each condition gives the correct averaged sum of $1/2$.

## Which fringe is dark?

For the individual predictions assume that at one laboratory the active gaps implement a single autonomous unitary group relative to storage. The same group must act on both arms and the diagnostic. One implementation uses the same local interaction region for both arms at disjoint times. Require ideal storage up to scalar phase or independently check an equivalent interaction picture. The generator may differ between laboratories. Differential switching errors, uncorrected storage dynamics and an arm-dependent frequency shift within one laboratory still matter.

Try local dates $t_i=t_0+g(pi+qm_i)$ with arbitrary $g\gt 0$ in each laboratory. The diagnostic separation is $\tau=3g(p+q)$. For the local generator H and input $\rho$, let $C(t)=\operatorname{tr}(\rho e^{-iHt/\hbar})$. The binary test gives $C(\tau)=0$. With signed active exposure A minus B,

```math
\Delta_Y=g[308p-80(p+3q)],\qquad
\Delta_X=\Delta_Y+\tau,\qquad
W_j=|C(\Delta_j)|^2 .
```

| p and q | $\Delta_X/\tau$ | $\Delta_Y/\tau$ | $(W_X,W_Y)$ |
|---|---:|---:|---|
| 20 and 19 | 1 | 0 | (0, 1) |
| 79 and 77 | 0 | −1 | (1, 0) |

The lag in X is exactly $(77p-79q)/(p+q)$ diagnostic intervals, the [interstation lag](CONTRAST_SWITCH.md#hold-out-one-reading) reproduced locally. Each station can test this with its own clock. Comparing their pairs tests transfer of the price ratio without equating their absolute rates or fixing a detuning between stations. This does not set the conversion for a remote signal or a geometric fit. The two-price proposal still has to describe these short and long exposures with the same local gain. A change in either price from one selected gap to another can spoil the individual predictions. For the negative dark lag use $C(-\tau)=\overline{C(\tau)}$. Apply the [error budget](CONTRAST_SWITCH.md#a-finite-error-budget) separately at each station with its own spectral and accumulated switching errors.

## A changed gate at 40 tests sensitivity to the incoming history

The adjusted marks on receipts 6, 7, 8 are 2, 2, 5 on row 4 and 2, 5, 5 on row 7. An independent timer on row 4 should give the fraction $f=p/(2p+3q)$ at receipt 7 and row 7 should give $1-f$. This fixes the X lag in local diagnostic intervals as $(389f-79)/(1+f)$, without an absolute unit.

For a control replace the first listed A gap with gap 6 and the first listed B gap with gap 7, keeping both channels. Row 4 gives the original contrasts. On row 7 **both** signed lags increase by $6gq$, or $38/39$ and $77/78$ of the diagnostic interval for the respective proposals. The sum bound remains. A single overlap zero need not fix the shifted contrasts. For example an equal superposition of two energies separated by $\pi\hbar/\tau$ passes the ideal diagnostic with a suitable detector and gives $W=\cos^2(\pi\Delta/(2\tau))$. Such a clock nearly interchanges the two contrasts on row 7 under the control.

An isolated clock started at clearance cannot reproduce the entire incoming word on both histories with identical preparation, detector and dates. At receipt 8 its dates coincide while the target bits disagree. The restricted two-answer test avoids that demand. A detector reading the marks directly beside an unrelated clock can give both archived answers while both fringes stay full. This breaks the instrument premise. The replay establishes the receipt schedules and conditional lags. The stopped copies, coherent gates, proper durations and fringe readings remain to be established.

Run **python3 -IBS reciprocal.py**.
