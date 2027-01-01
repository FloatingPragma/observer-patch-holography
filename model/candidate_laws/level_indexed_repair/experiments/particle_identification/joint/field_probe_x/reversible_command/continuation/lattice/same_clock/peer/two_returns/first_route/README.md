# Which door brought the first report?

**2a and 2b · Second bounded Level 202 placement.** At H = 1728345 two adjacent receipts can announce the same Y credit. On eleven returns, interchanging two local inlet priorities changes the first reporting door and the number of P contacts counted at that point. **H's own receipt number for the first report stays fixed on all eleven.** There is no issue by H between these two arrivals.

Use [the delayed returns](../../../../../../../../../../../experiments/tidal_shape/echo_feed/README.md). P = 1728332, Y = 1727670 and Z = 1728322. A specific example is the second series with 17 at D, initial doors 1 at F and 2 at Y. Y's reply at credit 26 carries an earlier H date corresponding to P contact 45.

| Inlet order at H | First door carrying 26 | H credit | P contacts elapsed |
|---|---:|---:|---:|
| Z before P | Z | 93 | 3 |
| P before Z | P | 93 | 4 |

The original order puts the P arrival at H credit 94, contact 49. H keeps the maximum Y credit so far. A repeated maximum alone cannot establish that P carried the same report. The [independent audit](route.py) checks P's mark at issue by following the matched payment records backwards. The [native control](swap.py) exchanges only the two priorities at H. All other payment words and Y's records of the outgoing H dates remain unchanged. Both reports are in the same intake. A three-versus-four difference on this comparison is insufficient to infer a shorter physical journey.

## Predicting the first door

Keep the six payment books at P, H, D, Y, U = 1727653 and Z. Use the H dates delivered at Y. Hide F = 1727667's book, all returning Y dates at H, the opening hands and the stock choices. This is a retrospective comparison on the two existing series. The following selector was developed using both.

Use the [P contact prediction](../../../../../../../../../../../experiments/tidal_shape/echo_feed/RESERVE.md) first. At the earlier H count $t$ delivered to Y, check for F at P's intake $t+2$. If present, P reports at contact $t+3$. Otherwise P reports at $t+4$, and another route can arrive just before P.

1. For a delayed report, stop just before that P receipt at H. Match the latest available receipt from Z back to its issue at Z. Use the sender's credit there as the cutoff when matching the latest receipt from U. Repeat from U to D. Count payments D has received from F through that cutoff.
2. Compare this count with $k$ if F first paid Y, or $k+1$ otherwise, where $k$ is the Y credit being reported. On these openings F first paid Y exactly when Y's first H mark is zero and either P heard F in its first intake or D's first entry was a receipt. The audit checks that empirical selector against F's book afterwards.
3. Equality predicts Z immediately before P. A deficit predicts P first. The threshold is the ordinal of F's first payment to D carrying the new credit. F's doors are D, Y, P in cyclic order. On a delayed return the group paying Y ends with P. The next group, funded at least by P and Y, skips P and pays D then Y. The D issue is therefore the first after Y's $k$th receipt. The replay checks the threshold and the immediately preceding issue using the sender records.

| Series | Reports | Delayed P reports | Z adjacent before P on delayed returns | Z brings the new mark first |
|---|---:|---:|---:|---:|
| Initial | 117 | 21 | 9 | 6 |
| Second | 145 | 33 | 20 | 5 |

All 262 first reports agree with the prediction. Simply seeing Z next to P would give 18 false positives among delayed returns. When Z brings the news first, the matched route is Y–F–D–U–Z–H. In all cases the named P report also follows Y–F–P–H.

Run `python3 -IBS route.py` here to replay the forecast and audit from the original archives. With NumPy and the native build dependencies, `python3 -IBu swap.py` repeats all 21 modified openings in both service traversal orders. The [swapped records](swapped.json.gz) contain H's complete word, successive Y marks and the changed reports as Y credit, earlier H count in P contacts, H receipt and the two P contact counts at first report. The opening, chart and all unmodified books come from the two source archives.
