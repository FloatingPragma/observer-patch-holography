# A payment can leave at one gate and return at another

On the fourth free release from 47, observer **13** paid 24 at its local receipt count **1915**. The payment travelled through 11, 2 and 1. Observer **4** received it from 1 at its own count **1904**. No other ring site received the surplus along that five-payment excursion. Across 64 releases, 118 excursions returned through their original gate, 80 returned elsewhere and 64 ended at the registered sink. The [two-receiver calibration](../TWO_RECEIVERS.md) assumes independent exterior branches. This one actual flight resolves a different boundary on the gravity team's ordinary settled patch. [Original free-release books](../../../../../../transverse_survey/reciprocal_beams/boundary_range/free_return/README.md) · [New observer comparison](read.py)

### What does the exterior do to a fresh release?

**2a and 2b.** Start on the archived bounded Level 202 source opening 1501, placement 0. The six ring observers in order are 13, 4, 15, 30, 47 and 26. Their exterior neighbours are 24, 1, 28, 51, 70 and 45. These are compact station labels on this experiment's own chart. Every working site has a resident after ordinary settlement. On a separate continuation for each exterior donor, admit 512 additional grants one at a time there. Park the six ring observers so they each keep the first arrival of each flight. Every other station pays any surplus through its ordinary next door. The experiment retains all holdings, doors and notebooks between launches. The funding station marks each exposure and the receiver dates its receipt. At the patch sink the last working payer supplies the only record. This experiment uses the registered sinks and finite extent of the original opening. The large physical names in the [separate six-station preparation](../README.md) denote a different mounting. [Plan](PLAN.md) · [Acquisition](acquire.py) · [New paired tickets](books.json.gz)

| Exterior donor | First receipts at 13, 4, 15, 30, 47, 26 | Escape to the patch sink |
| ---: | --- | ---: |
| 24 | 282, 40, 8, 5, 12, 45 | 120 |
| 1 | 39, 272, 39, 11, 5, 11 | 135 |
| 28 | 7, 40, 282, 43, 10, 4 | 126 |
| 51 | 4, 10, 43, 279, 40, 10 | 126 |
| 70 | 12, 5, 10, 41, 280, 44 | 120 |
| 45 | 45, 11, 5, 11, 44, 284 | 112 |

Every donor produced a paid receipt at every other gate’s ring station. If all other exterior stations hold their first receipt, the donor still pays through every one of its own three doors. Every cross-return disappears. Repeating all twelve open and closed programmes on opening 1502, placement 3, gives the same distinction. Both arrivals and misses are retained. The original free flight from 13 to 4 locates a cross-return even with the ring and all the intervening stations allowed to forward.

### Predict the first receipts without using the exterior experiment

Earlier, the six **interior** donors each funded 512 grants on the unrestricted settled patch. Each ring observer reported the payments it made. Let G contain those issue counts divided by three times the dose. At complete turns the interior balance operator A has diagonal 3 and entry −1 at each of the two ring neighbours. The matrix of returns from exterior gates to the ring is

$$
K = A-G_{\rm ring}^{-1}.
$$

To see why, write D for the exterior block of the full grounded three-door operator and B for the incidences between ring and exterior. Elimination gives $G_{\rm ring}^{-1}=A-BD^{-1}B^T$ in the balanced limit. The exterior continuation with the ring absorbing has the same D. Its first-return response is $BD^{-1}B^T$. The earlier interior counts therefore give a point estimate of every entry of K. They supply no individual flight times or electric charges. [Interior readings and original calibration](../../../../../../transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/resistance/README.md)

A second calculation bounds incomplete turns on this finite patch. Give potential one to the chosen ring catcher and zero to the other ring sites and the sink. Each exterior value is the average at its three doors. On a complete turn the change in this potential sums to zero. On the one or two payments left after taking out the complete turns, the absolute error at a site is at most its largest single door difference. With exterior holdings restored, summing these bounds gives an absolute count error below **9.680 receipts** for each catcher, independent of dose. The reader encloses these harmonic values with the original patch contacts and an independently checked upper bound on the residual. For a launch from 24, the six integer windows at dose 512 are **274–291, 31–49, 0–16, 0–11, 5–19 and 38–53**. The table gives the observed counts. All 144 catcher readings across both doses and both openings satisfy their individual bounds. At dose 512 the largest difference between an observed fraction and the point forecast from the interior books was less than 0.008. [Finite bound and forecasts](forecast.py)

### Does it also work when everyone keeps moving?

Divide each unshuttered flight from 47 into the intervals outside the ring. Count departures at each gate and multiply the six counts by the return matrix estimated from the earlier interior payments. Compare the six predicted totals with the actual receipts back into the ring. On the 64 releases at 1501/0 the gate departure counts were **36, 32, 35, 46, 67 and 46**. The predicted returns were **28.98, 25.14, 27.84, 35.18, 45.99 and 36.30**. The observers received **28, 25, 28, 35, 46 and 36**.

The same matrix was frozen for all sixteen source preparations on opening 1503. Only the observed number of departures at each gate on that preparation was supplied to the forecast. All **96** destination totals, and the earlier six, lay within one payment of the point forecast. The maximum deviation was less than 0.987 across the 102 readings. The finite proof gives the wider bound above. A population forecast does not assign an unseen individual departure to a later arrival. Here the matched journals allow that stronger identification for the recorded flights. [Held free histories](../../../../../../transverse_survey/reciprocal_beams/boundary_range/free_return/held-books.json.gz)

For OW-20, measured escape and return can now be accounted for while comparing static signals on these two apparatuses. The electric source, physical range and force unit are still open. For gravity, the same procedure can test a boundary effect on a separately enrolled source and detector. This experiment gives no measured area or gravitational attraction. Run `python3 -IBS read.py` for the independent ticket and forecast check. Run `python -IB acquire.py` with the simulator dependencies for the two native source preparations.

A four-contact exterior path on the distinct physical-name ring guarantees a cross-return in 81 grants. The receiving station recorded the first one on grant 13. [Physical-path control](PHYSICAL.md)
