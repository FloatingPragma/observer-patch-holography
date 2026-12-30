# Can five readings locate and weigh a single source?

On a bounded Level 202 pickup, five corrected payment counts identify the location and strength of a single positive work deposit anywhere among thirteen working homes. All thirteen held trials gave the assigned site and grant count. At the two original weighed catches, **two of the collectors already rule out every positive redistribution to other homes**, even with the total work unknown.

## What the observers read

Keep the two signed bond counters P (32674307 to 32674310) and Q (32676868 to 32676893) from the [reciprocal calibration](../README.md). Add three ordinary collecting neighbours U = 32670721, V = 32674315 and Z = 32676889. Each selected payer counts outgoing payments to the named partner minus incoming payments from that partner. Each collector counts the receipts in its own book.

A small load can leave a door part way through its three-position turn. To measure the correction, each of the thirteen workers sells its next payment on a spare copy before discharge, then again on a spare copy after discharge. Each comparison uses that observer’s own issue and receipt numbers. These are ordered local cuts with no assumed rate. A complete three-door turn contributes zero correction. For an outlet whose calibrated response to a unit at u is h(u), an issue from u to v has correction h(u) − h(v). The full-turn identity 3h(u) = Σ h(v) makes the accumulated correction depend only on the two surveyed door positions. Adding it to the raw outlet count gives the sum of h over the source loads. The signed bonds use the corresponding identity after subtracting the signed crossing. The [reader](read.py) takes the five counts from the five named local books and combines them with the surveys. All other payment books are retained for auditing.

**Independent calibration.** The four end drives of P and Q were already measured. For each selected collector, buy 4,032 admissions at each of its working neighbours and count complete turns at every working home. By reciprocity the sum of those profiles gives that collector’s response throughout the pickup. Two of the five neighbour drives were archived A/B calibrations. The other three were purchased at 32670726, 32676864 and 32676866. Each restored every surveyed door. The reader checks the full-turn identities at all thirteen homes, with unit boundary value at the selected collector and zero at the others. This fixes the profile uniquely by finite harmonic extension. No small challenge load enters the calibration.

## Original captures and held predictions

The five coordinates below are 4,032 times the corrected readings. Each row comes from a genuine single release, with the transferred work and the receiving neighbour’s signature checked in the original archive. Inference uses only proportionality to a calibrated column and its overall scale.

| Preparation | P | Q | U | V | Z | Inferred work |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Blank | 0 | 0 | 0 | 0 | 0 | 0 |
| A at 32676894 | 84 | −324 | 48 | 6 | 1,596 | 1 |
| B at 32674330 | 70 | 30 | 8 | 1,541 | 14 | 1 |
| A stopped at 32676893 | 252 | −972 | 144 | 18 | 756 | 1 |
| A stopped at 32676868 | 672 | 1,440 | 384 | 48 | 672 | 1 |
| A stopped at 32676871 | 294 | 630 | 840 | 21 | 966 | 1 |

Single grants placed locally at all five sites give the same corrected readings. For example, the diverted work at 32676893 and its local replacement give raw Z counts of one and zero. The paid door surveys recover 756/4,032 in both cases. The [original A/B books](../../books.json.gz), [two early stops](../../stops.json.gz) and [final diverted stop](../../third.json.gz) each preserve genuine individual redemptions, replacements and blanks.

The [public plan](https://github.com/FloatingPragma/observer-patch-holography/commit/ba80ac8dc1e5c48b61b6a97f78edc8fbbc1a2ebc) fixed thirteen further single-site challenges with doses from one to seven. The classifier received the five observations alone and identified every location and amount before the verifier compared its answer with the separate funding entries. Source and amount were published in the plan and withheld from the classifier. The new archive also has a blank and four actual two-unit purchases. Both collars (three and five), both inlet priorities, and both service orders reproduced all answers.

Two signed bonds alone can give the same reading for one grant at 32670725 and three at 32670726. Using the surveyed topology, enumeration of all 299 selections of zero to three ordinary collectors shows that two triples suffice, each containing U, Z and either 32674315 or 32674325. No smaller selection suffices alongside these fixed bonds for every single source of unknown strength.

## What two collectors prove at A and B

After the held trials we compared the ratio V/Z. Its value at A is **1/266**. Every other home has V/Z at least **1/238**. At B the ratio is **1,541/14** and every other home has V/Z at most **197/14**. Z’s response is strictly positive at every working home.

Let x(u) ≥ 0 be the strengths of any nonzero additive mixture. Its corrected V/Z is the weighted mean of the single-site ratios, with weights x(u) Z(u). Thus the A ratio requires all contributing work to be at A. The B ratio requires all contributing work to be at B. Moving any positive fraction to a different home makes an exact change in the reading, whatever the total dose. Two coincident contributions at the original home have the same reading as their sum. The full surveys used to correct V and Z remain part of this single-release measurement.

For finite resolution, use V and Z in the table’s scaled units. Every unit away from A adds at least 28 to 266V − Z, attained at 32670726. Every unit away from B adds at least 56,448 to 1,541Z − 14V, attained at 32674335. The corresponding excess divided by 28 or 56,448 bounds the total work away from the target from above. With absolute readout errors εV and εZ, add 266εV + εZ or 1,541εZ + 14εV to the measured excess before dividing.

### Would those two ratios also fix the electric unit?

The same signed books admit an explicit alternative detector calibration. Give B’s two private outlets 32674315 and 32674325 gain 1/4 apiece, give **32674332** gain 3/2 and give every other outlet gain one. The compensating outlet 32674332 is distinct from collector **Z = 32676889** in V/Z. These gains give every working home except B a unit response and give B one half. At 32674335 the full turn averages the responses at B, 32674328 and 32674332: (1/2 + 1 + 3/2)/3 = 1. At B it averages (1 + 1/4 + 1/4)/3 = 1/2. The other eleven full-turn identities also hold.

On the actual restored 4,032-grant A and B runs the weighted totals are **4,032 and 2,016**. The same two books contain raw (V, Z) counts **(6, 1,596)** and **(1,541, 14)**, preserving both extreme ratios. The independently funded 32674335 and 32674328 drives each return 4,032 weighted units. On the original single redemptions and their replacements the paid door correction gives A one and B one half. Thus the extreme ratios locate positive work while leaving the proposed electrical gains undetermined. An independent electric reading at 32674332 in the same unit as A could distinguish unit gain from 3/2. It must couple to the electric generator on the observed product.

## The closest two-half alternatives

For each single unit we tested its five-component prediction against all 90 unordered pairs of half units, including coincident pairs at other sites. The only omitted pair leaves both halves at the original site. At least one coordinate differs by at least 90/4,032 across all thirteen targets. The sharp largest-coordinate differences for the nearest alternatives to A and B are 280/4,032 and 475/4,032 respectively.

The corresponding **native** tests doubled each allocation so that every grant was an integer. Two at A versus one each at 32676866 and 32676893 differed by 560/4,032 at U. Two at B versus one at B and one at 32674335 differed by 950/4,032 at V. On that second comparison **all five raw payment counts were identical**. The paid final-door comparison made the difference measurable. The 1,170 comparisons in the finite calculation use calibrated additivity. The fractional preparations are predictions of that coupling. An arbitrarily small displaced fraction can give an arbitrarily small change.

Allowing the total dose to vary at arbitrary targets matters. Equal halves at 32670726 and 32676866 have exactly the same five corrected readings as **3/2 at 32670725**. Two more such pairs occur; the verifier lists their addresses. The strict two-collector result for A and B survives this control.

**Physical scope.** The apparatus identifies the support of recoverable work on these thirteen homes, including the two weighed products and the three stopped transfers. To apply the conclusion to electric charge requires an independently established common, additive coupling for independently isolatable charged products. Opposite signed contributions, products invisible to both collectors, and destinations outside this pickup are outside the proved domain. OW-01 and OW-12 retain this premise.

Run `python3 -IBS read.py` for the cold reconstruction and `python3 -IB acquire.py` with the model dependencies to reproduce the new signed books. The [native archive](books.json.gz) has SHA-256 `0a4c32a4291c99ed55d7806e9c55779b0917d27cb0e273264e50fb2728947a01`. [Collider replay](replay.json)

On a [second opening around B](../extended_pickup/README.md), two receivers redeemed 2,731 of 5,421 payments for the same number of witnessed jobs. Transferring these two unit gains and requiring the other gains to be nonnegative excludes the earlier half-unit calibration on this opening.
