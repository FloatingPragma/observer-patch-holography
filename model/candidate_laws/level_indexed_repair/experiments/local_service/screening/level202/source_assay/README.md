# Three source signs, the same two receipts and the same paid tasks

Observer 0 received one payment from 3 at credit **1,957**. Observer 5 received one from 12 at credit **1,937**. Those two complete compact payment journals recur in three five-unit releases with independently measured source increments **−1, 0 and +1 modulo three**. On separate copies, 0 could then pay 5, and 5 could pay 0, without a new grant. Each received a refusal on its next request while the other stations waited. [Native records](control.json.gz) · [Independent reader](read.py)

| Funded station | Unit weight with 0 as +1 | Measured increment for five units | Door contribution at clearance | Receipts at 0 and 5 |
| --- | ---: | ---: | ---: | --- |
| 40 | +1 | −1 | +1 | 1 from 3, 1 from 12 |
| 23 | 0 | 0 | −1 | 1 from 3, 1 from 12 |
| 10 | −1 | +1 | 0 | 1 from 3, 1 from 12 |

The two retained units contribute +1 in all three releases. The remainder of the conserved reading lives in earlier door changes. Each gate saw the same incoming side and five-bit payload in all arms. With equal enrollment, any guess of the source sign from those two books and the two work tests succeeds at most one time in three. The preparations were selected for this comparison from earlier door calibration and verified in fresh native runs. The three different sources lie within four working contacts of 0. No distance in metres has been assigned to those contacts. [Selection and controls](PLAN.md) · [Dose search](find_control.py)

### What the source stations can measure

Use the same bounded Level 202 postflight, seed 1499, placement 1, as the experiment in which 0 located funded work at unknown dose. Each rerun first reproduces the settled postflight. The laboratory then admits the pulse and schedules each excess through the ordinary ready doors until it reaches an absorbing outlet or a waiting gate. The gates’ credits count their own receipts. A source grant increases stock. A paid transfer also advances the payer’s next door. A conserved ternary sum over local stocks and door readings therefore needs a stock weight at each station, with the three neighbouring weights summing to zero modulo three. Ground the original collector at zero. The earlier classification proves the necessity of these equations for an additive local stock-and-door inventory conserved at every ordinary working transfer. [Finite classification](../../../../particle_identification/charge/CLASSIFICATION.md) · [Earlier source bounds](../payer/README.md)

The previously measured contacts of all 6,426 working stations give **62 independent solutions**. Exactly 3,014 stations have nonzero weight in at least one. Every solution gives zero to 3, 7 and 18, the donors used in the earlier funding experiment. Calling the unit at 0 positive fixes an orientation. Among the 33 enrolled non-gate sources, the weights at 40 and 54 must then be positive, at 10 and 16 negative, and at 22 other stations zero. The remaining seven depend on the chosen inventory. The three table entries hold for every inventory with that normalization. [Exact equations and back-substitution](weights.py)

For the broad calibration choose free coordinate 6448 and set the others to zero before normalizing at 0. On a copy of each scientific cut, 1,304 reporting stations receive one probe grant each. Each makes just its first payment. Its own paid side and the recipient’s matched receipt tell how far its door has moved from the separately probed blank. The reader combines those door changes with the two gates’ observed excess. It uses the source label only to check the forecast after reading the assay. This is a pooled measurement. Neither gate receives those 1,304 reports.

A second reading needs only the eight possible source stations with nonzero weight on this calibration (10, 12, 16, 40, 42, 44, 48 and 54). Each is clear at both ends and hence admits exactly its number of scientific issues less its incoming receipts. The weighted sum of those eight differences agrees with the independent first-door assay on every shot. This shorter comparison uses the known 33-station source menu and includes the possible donors themselves. No donor identity or total dose enters its sum.

### A detector route that failed away from calibration

In the initial 100 exposures we tested the blank and doses one, two and three at each source. At dose one both gates were silent throughout. At dose two, funding 3 or 40 gave the same genuine arrival at 0 with different pooled source readings. A subsequent scan selected dose five as the first eligible dose from four through 32 at which both gates receive a payment and all three forced readings can occur with identical gate records. [Initial books](books.json.gz) · [All readings](readings.json)

Outside the source menu, observer 61 was the lowest numbered station whose **own receipt clock** distinguished the three dose-five preparations. It remained free to pay. The association was five receipts for −1, six for zero and four for +1. We froze that lookup and admitted five units at each of the other thirty sources on separate copies. It gave **five wrong signs and 25 unfamiliar counts**. All five wrong answers concerned sources whose sign is fixed by normalization at 0. This excludes that clock calibration as a transferable sign detector on this preparation. [Held-source books](transfer.json.gz)

### Reopening a gate checks the conservation premise

If both waiting stations can keep all their receipts permanently, the equations admit a 63rd independent solution. Holding 5 creates this extra freedom. In the original paid reopening, 5 sent its first three units to 0, 12 and 14, all on its own credit 3,784. Its door returned to its initial direction. For the exhibited extra solution those three payments change the proposed total by +1. All other forwarding sites still satisfy the three-door equation. Thus a sign constructed by permanently withholding issues at 5 can fail on the ordinary law. [Matched reopening](../books.json.gz)

This establishes a source comparison and a separate local work test for OW-01 and OW-20. The finite meter wraps modulo three. It supplies neither an electron charge unit nor a charge-dependent force at measured separation.

Run `python3 -IBS read.py` to verify the complete basis, receipts, held forecasts and independently paid assays. Run `python3 -IB acquire.py`, `python3 -IB acquire.py --control` and `python3 -IB acquire.py --transfer` to reacquire all 133 exposures from the native postflight.
