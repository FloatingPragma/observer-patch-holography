# A displacement measured at 5 predicts the reverse at 11

**2a and 2b · OW-03/30.** Two different receipts shift three clock gaps apart. With donor A, 5 sees the change first. With B, 11 sees it first. The changes add when both donors act. The two observers can also use their own issue counts to predict each other's later readings before the clock gap closes.

Use the [same 1744 records and windows](README.md). At 5 listen to 8. At 11 listen to 14. Each observer marks receipts from 0 numbered $7n+1$ through $7n+8$, where $n=15+k$. Date each receipt by the number of issues already made locally. Count the chosen payer's receipts between successive marks, including the opening date and excluding the closing date. This keeps receipts with the same issue count together.

## Calibrate in one direction

The blank counts are 1 0 1 0 1 0 1 at 5 and 1 1 0 1 0 1 0 at 11. Subtract these counts. Write $d_j$ for +1 in gap $j$ and −1 in the next, numbering gaps 0–6 cyclically. Use only the first ordinary-priority blank and A trial with 300 at both reserves and A admitted at receipt threshold 12 to set the displacement. On A, 5 sees $d_3$ and 11 sees $d_6$. The unique cyclic shift is three.

| Donor | At 5 | At 11 | Records |
|---|---|---|---:|
| Neither | 0 | 0 | 18 |
| A | $d_3$ | $d_6$ | 110 |
| B | $d_5$ | $d_2$ | 110 |
| Both | $d_3+d_5$ | $d_6+d_2$ | 294 |

The prediction on B is that the $d_2$ seen at 11 reappears as $d_5$ at 5. The table and two further periods agree on every record. The readers were chosen retrospectively. These are the same 532 records, including repeated preparations. For the 96 controls with zero or one grant at 32, the counts at 11 persist and the counts at 5 change every time. Splitting ties by receipt order instead of grouping them changes both words on all 266 reversed-priority cases in the main panel.

## A prediction before the later receipt

Read the following receipt ordinals on the named contact. Subtract $15n$ from each observer's own issue count at receipt. Each row gives two alternatives in corresponding order.

| First reading | Issue count | Later reading | Predicted issue count |
|---|---|---|---|
| 8 to 5, receipt $4n+2$ | 5 or 6 | 14 to 11, receipt $4n+3$ | 10 or 12 |
| 14 to 11, receipt $4n+1$ | 2 or 4 | 8 to 5, receipt $4n+3$ | 9 or 11 |

All **1,064** predictions agree. From the first reading take the next payment to 0 and then 0's next payment to the other observer. Each path arrives strictly before the target receipt. Waiting until the closing clock payment of the leading positive gap would lose strict precedence on this path in 202 B-present cases. This checks causal order. No extra report was sent and the two receipts need not carry the same disturbance.

## Correlations and their limit

On either single source, let $X$ be the leading difference and $Y$ the other. The predicted sum $\sum_{t=0}^6 X_t Y_{t+\ell}$ is 2 at lag 3, −1 at 2 and 4, and zero elsewhere modulo seven. All measured lags through 14 agree using the actual continuation. The shift acts on every nonconstant Fourier component. These harmonics belong to one repeated pattern. The shift is defined modulo seven and does not give a speed or wavelength.

Uniformly sampling seven starting phases gives stationarity within the measured stretch. Reflection $t\mapsto 2-t$ exchanges A and B and negates both differences. The squared readings are therefore time-reversal symmetric in an equal mixture. For the centred square $X^2-2/7$, the correlations multiplied by 49 begin **10, 3, −4**. The reflected two-by-two matrix has determinant −49 in this normalization. A reversible diffusion or positive Euclidean transfer would require a nonnegative second lag. Thus this travelling pattern fails that interpretation. Classical routing remains possible. No massive dispersion or independent rest frequency follows.

Run `python3 -IBS return_phase.py` here for the [exact checks](return_phase.py).
