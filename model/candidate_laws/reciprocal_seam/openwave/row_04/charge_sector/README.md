# When do the two contact readings force the charged single to stay?

A strict double–vacancy contact creates two singly occupied homes. In the sharp electric preparation one home reads charge −e and the other reads zero. On the calibrated material code there is exactly one internal level with the joint reading (one load, −e). A second independently installed stock with those same readings realizes the same sharp tag. The native load-one response and its calibration have a separate experimental history in the [rest-energy investigation](../../row_02/electric_localization/README.md). This comparison asks how much of its later localization follows from the contact's total load and charge alone.

## What the spectrum implies

The joint (load, charge/e) spectrum is (0, 0) on vacancy, (1, +⅓) on each of three colour labels, (1, 0) and (1, −1) on the two weak labels, and (2, −1) on the double. Take the input at the born home to be (1, −1). Enumerate all ordered output pairs with the same total load and charge. Their span contains every output permitted by those conservation laws, including coherent superpositions and states correlated with an unobserved field. If only one home reading occurs in that span, its calibrated home detector reports that reading with probability one. This conclusion needs the conserved *sharp sector* for an individual preparation. Equality of two ensemble means alone would be insufficient. [Signed-port calibration](../../row_01/regional_moments.py) · [Native repair and electric balance](../../../SPEC.md#electric-seams) · [Enumerated spectra](counts.json) · [Formal charge-history implication](ChargeHistory.lean)

| Peer's incoming load and charge | Later contacts | Does conservation force the home to read (1, −e)? | If both addressed loads also stay fixed |
| --- | ---: | --- | --- |
| Vacancy, 0 | 70,839 | The single could move into the vacancy. | Forced. |
| One load, −e | 85,705 | **Forced.** Two loads with total charge −2e can only be two charged lower weak singles. | Forced. |
| One load, 0 | 85,813 | Either home can carry the charge. A double and vacancy also have the same totals. | Either single can carry it. |
| One load, +e/3 | 233,214 | The charged weak stock and the colour stock can exchange places. | Either order is possible. |
| Double, −e | 70,482 | Both homes must keep charge −e. Either could carry the double. | Forced. |

For example, home 1430257814 registered formation at local dependency rank 1. At rank 5 it compared its charged single with a second charged single at 1430257897. Two negative units at total load two force both readouts. At rank 22 the same home compared with vacant 1430257820. A booked exchange with a vacancy can actually move the tag, as the separate [vacancy delivery control](../../row_02/electric_localization/README.md#two-small-level-202-camera-cuts) demonstrates. The two named contacts therefore impose different constraints on the same formed home. Dependency ranks order the comparisons. No elapsed proper time is inferred.

## Can the two charged stocks identify the original source?

Use the first subsequent contact of 1430257814 with charged neighbour 1430257897. On fresh sharp copies, herald the native birth with the charge at home or at its held partner. Both arms have the same total birth charge; only its location changes. Keep the neighbour charged in both arms. The two contact observers read whether they have a charged single after this one encounter. Compare native service, a full flux-accounted exchange, and a coherent half exchange. The two exchange settings are interventions at the stated quiet contact. The archive contains the native sharp realization.

| Operation | Charge heralded at home: home / neighbour | Charge heralded at held partner: home / neighbour | Difference attributable to the herald: home / neighbour |
| --- | --- | --- | --- |
| Native quiet service | 1 / 1 | 0 / 1 | 1 / 0 |
| Full exchange | 1 / 1 | 1 / 0 | 0 / 1 |
| Coherent half exchange | 1 / 1 | ½ / ½ | ½ / ½ |

These are exact probabilities on the declared matched preparations. The native instrument returns each stock. The full exchange swaps the two stocks with the matching flux shift. For an incoming sharp word the identity and exchanged branches of the half exchange have relative amplitude i. When their outgoing words differ the individual charge pointers distinguish the alternatives; when they coincide the unitary gives one certain reading. Both contact observers can therefore see charge with certainty on the saturated arm even while their ability to locate the *difference made by the birth* changes. [Replay and spectra](census.py) · [Native sharp words and interventions](counts.json)

## What happened on the Level 202 release

The reporting core at radius 3,000 contains 577,724 strict formations with both homes certified. Both peers agree on the charge transfer at birth. Of the charged homes, 197,422 have no subsequent material contact in this batch, 214,551 have one and 165,751 have two. The 546,053 later contacts in the table all register zero current under native quiet repair. Each peer's charge before that comparison was recovered from its preparation seal and the signed transfers preceding it on its own contact history. Summing all admitted transfers independently recovers its settled charge. [Full census and witnesses](counts.json) · [Earlier independent birth and current census](../../row_02/electric_localization/full-r3000.json)

For 37,616 birth histories with at least one later contact, **every observed incoming contact sector** forces the home tag by total load and charge. The count rises to 117,666 if both addressed loads must also be preserved. These statements condition on the actual peer readings in those histories. A different rule could change what a peer brings to a subsequent contact. Meeting a second identical charged single also leaves the two stocks individually indistinguishable. Through the remaining incoming sectors, observers still measured native retention. A coherent exchange between unequal singles can conserve both loads and total charge and spread the sharp location reading. An independent account of that transport choice, or a localized excitation protected across the alternatives, remains necessary for a full-row filing. The contacted material code, the sharp tag and the coherent pair have different measurable properties. [Row 4 comparison](../PERSISTENCE.md)

## Replay on the native archive

Release `20261203-electric-seams-v1`, run `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The reader checks all six input array digests, both ends of each selected birth and later comparison, and the full set of possible local output sectors. The archive was read from My Passport. A local copy obtained from the [public manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) supplies the same inputs.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.charge_sector.census "$RUN_DIRECTORY" --verify
```

The Lean proof gives four specific implications. `lower_iff_readings` identifies the native stock line from the calibrated load and charge. `lower_at_each_receipt` carries this reading through every verified zero-current prefix with one surviving load. `both_lower_iff_totals` and `lower_pair_after_contact` certify the saturated two-stock case. The archive supplies the measured signed currents and mutually endorsed loads. The proof does not assume that the quiet service preserves a hidden phase.

```sh
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/charge_sector/ChargeHistory.lean)
```

This was a retrospective analysis of the complete reporting core on a single sharp electric preparation. The table counts contacts, including repeated contacts of the same born home. Its entries carry no statistical extrapolation to another seed or to unobserved service.
