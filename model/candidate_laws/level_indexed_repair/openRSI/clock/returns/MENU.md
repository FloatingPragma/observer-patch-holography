# Which returns survive shifting the purchase threshold?

**2a and 2b · Level 202, seed 1486 · separate two-reading panel.** At 8, compare the intake containing a return from 21 with the triple count of 19. All 288 settings retain the last comparison. Only 160 keep all four previously used rows. The earlier payments give a common calibration for all 288. The altered returns tighten the allowed recovery time at 21.

[Reader](menu.py) · [Archived preparation and reports](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/two_readings.py) · [Original four returns](README.md) · [What a direct return would measure](ECHO.md)

## What the thresholds change

Keep $K=42+2s$, $T=82+4s$ with shifts $0,4,10,17$. Use both routes, commands and priorities. The purchases at 8 and 23 have thresholds $e+6s,f+6s$. In the table subtract T from the triple numbers. Each row uses two consecutive returns to 8 from 21. Each return on the right takes two responses at 21 since the one on the left. Both intervening inputs come from 8, indexed by the corresponding triples of 19. Other payers can join.

| When | Earlier return | Input one | Input two | Later return |
|---|---:|---:|---:|---:|
| All | −17 | −16 | −14 | −13 |
| All | −13 | −12 | −10 | −9 |
| $e=113$ | −9 | −8 | −7 | −6 |
| $114\le e\le116$ | −5 | −5 | −3 | −2 |
| $e=117,118$ | −5 | −4 | −3 | −2 |
| All | −2 | −1 | +1 | +2 |

At $e=113$ the next return from −6 to −2 takes **three** responses at 21. The first has no input from 8. We use only its endpoint. For all other thresholds the row from −9 to −5 has inputs −8 and −6 as before. The three classes have 64, 160 and 64 settings respectively. Both control and active thresholds enter these counts.

## What follows for the clocks

Use the [fixed directed flight and timer assumptions](README.md#what-the-dates-mean). Assume regular period P at 19 through $T-2$. In each class the selected three-period gap gives $2w_{21}\le3P$. Apply [the return equation](README.md#three-earlier-returns-calibrate-the-fourth) at −13 and −9. Subtracting the two equalities again gives $Q=P$, hence prompt responses at 8 and
$$
 h_8+d_{8,21}+h_{21}+d_{21,8}=P .
$$
For either altered class the two selected inputs are one period apart. Write j for the end of its three-period gap. The term from the first input is $s_{j-2}+P+w_{21}$ and cannot exceed $s_j$. Thus **$w_{21}\le P$** on those 128 settings. For example $w_{21}=5P/4$ satisfies the original four local equations with a regular source and prompt 8 but fails this test. This comparison concerns the equations at the selected returns only.

The last row is common. If the three following source periods through $T+1$ are at least P, the period ending at $T+2$ must equal P. The [matched comparison](MATCHED.md) also applies. At fixed thresholds, shift, priority and route, reversing the command preserves the signed books and grants at both 8 and 21 in all 144 comparisons. At receipt K of 19 the excess above $K-2$ changes in 128 and stays zero in 16. Here the excess is read directly from 19. No earlier four-entry tag at 23 is assumed.

On both paths from K via 10 and 38 the first subsequent payments reach 23 on opposite sides of 40's triple $T+4$ when priority reverses, for all 144 priority pairs. The [two-direction comparison](DIRECTIONS.md) needs only the last return, that order via 10 and the nominal timing, all verified here. Thus the same exclusion applies wherever the positive pulse and proper sponsors are proposed on this panel. This supplies no evidence for a pulse on a zero-excess setting.

Run **python3 -IBS menu.py** here. It reads the archived digest, checks the two report registers, grants, purchases and nominal prediction, and recovers the local comparisons on both priorities.
