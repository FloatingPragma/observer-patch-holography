# Can three receivers weigh both catches on the original flight?

Yes. When the two captures at rest were redeemed together on the bounded Level 202 pickup, receivers 32670721, 32674315 and 32676889 measured **one unit of work at A and one at B**. Their three readings rule out any positive work at the other eleven enrolled homes, even when the receivers have no prior information about the number of sources or their total strength. Each single, the blank and the matched refills gave their predicted readings. [Forecast before acquisition](https://github.com/FloatingPragma/observer-patch-holography/commit/e1cdc633c9ee5d5cdf4a9ab1a968ef48b9ffaee3) · [Original moving captures and separate redemptions](../../../README.md) · [Signed comparison books](books.json.gz)

## Reading the joint capture

Each receiver counted its own receipts until the pickup cleared. Paid opening and closing door surveys at the thirteen working homes accounted for the last partial turn at each door. Calibration used independent funded drives and the measured contact roster. The warmed calibration and the original flight have different initial doors. Each redemption uses its own measured opening and closing surveys, on the same thirteen-worker contact roster. The resulting three corrected counts U, V and Z are shown multiplied by 4,032. These count work on the receiver's own pages. They require no conversion to seconds. [Derivation of the corrections](../single_source/README.md)

| Redemption | U | V | Z |
|---|---:|---:|---:|
| Blank | 0 | 0 | 0 |
| A only | 48 | 6 | 1,596 |
| B only | 8 | 1,541 | 14 |
| Both | 56 | 1,547 | 1,610 |

Consider the reading **S = 14,639 U − 72 V − 440 Z**. It vanishes separately on A and B. On a unit at any other working home its smallest value is 290,304, attained at 32674335. The measured turn and payment balances make each corrected reading additive. Therefore a nonnegative load with S = 0 is confined to A and B, and the independent U and V readings determine both amounts. This proof allows arbitrary nonnegative real weights. Physically adding one grant at 32674335 to the joint redemption increased S by exactly the stated minimum. With errors bounded by εU, εV and εZ in the displayed units, the total off-pair work is at most (S measured + 14,639 εU + 72 εV + 440 εZ)/290,304. The archived books are exact finite counts.

## Locating two unknown sources

For arbitrary locations, the observers also counted two previously calibrated signed bonds, the total receipts at all twelve collecting homes, and two new signed bonds H (32676864 to 32676871) and J (32674330 to 32674335). Four purchased endpoint drives calibrated H and J. All 715 sets of four distinct site responses are linearly independent over the rationals, hence also over the reals. An equality between two distinct assignments, each supported on at most two sites, would give a dependence on at most four sites. This proves uniqueness even for signed differences between preparations. The all-collector total supplies the net change in granted work because each worker starts and finishes with its reserve intact.

With the positions and paid amounts withheld from the reader, the same rule found both in **all 78 two-site purchases**, at both collar widths, priorities and service orders. Subtracting the two equal-budget single flights recovered +1 at A and −1 at B from their records. The sign here measures an increase or decrease between preparations.

| Equal-total control | Earlier five readings and total | H on the two preparations | J on the two preparations |
|---|---|---:|---:|
| Four grants, two candidate placements | Identical | −1,680 / 2,352 | −48 / −48 |
| Five grants, two candidate placements | Identical | −462 / −462 | −4,938 / −906 |
| Three grants at one site or one each at three sites | Identical | −4,410 / −378 | −126 / −126 |

The controls explain why both additional meters matter. With H alone one four-site dependence survives. With J alone two survive. The three-receiver proof for the original joint pair has the wider source-count domain because it uses positivity. General signed distributions on more than two sites can remain indistinguishable.

**OpenWave scope.** The test establishes how observers separate, locate and weigh two purchases of the same calibrated work. OW-01 and OW-12 still require the electric response of the isolated products or constituents. Neither the sign of a difference between purchases nor the success of the location proof identifies electric charge. The measured joint redemption provides a further control for the OW-02 work comparison. [Scorecard](../../../../../../../SCORECARD.md)

Run `python3 -IBS read.py` here for exact archive-only verification. In the law environment, `python -IB acquire.py` repeats the native purchases and byte-compares the archive. [Protocol](PLAN.md) · [Replay](replay.json)
