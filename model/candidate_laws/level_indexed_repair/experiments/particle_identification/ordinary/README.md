# A directional signal on the ordinary, fully funded Level 202 sphere

On its own clock, physical observer **(697, lane 0)** can decide whether a source two contacts away, **(651, lane 0)**, began by paying through side 2. The observer needs its first paid door and the payers on three of its receipts. By credit 13 it has calibrated its detector. The deciding receipt arrives between credits 15 and 23. This holds for **every assignment of starting doors on the complete Level 202 sphere**, with stock four, the physical collector convention, ascending receiving priority and ordinary alternating service. The two specified random openings also let 697 identify the source's exact first paid side. [Native receiver records](records.json) · [Local decoder and both unmodified openings](decoder.json)

The signal is a difference in ordinary traffic. At first the working stations send on all three sides. When a collector deprives a nearby register of an incoming payment, that register eventually has too little to pay all three neighbours. Its initially ready door now affects *which* neighbours get paid. That difference reaches 697 through (650, lane 1), whose third door leads to collector 653. No labelled source, added grant, mounted gate or observer-independent clock enters this measurement. The source can check its first paid door in its own book. Its first four full visits on the two recorded openings had identical sets of payees in all three source settings.

## The measurement at 697

Call the station's own first paid side its column. Look up the relay row from the receiver's **own** book. Payer 699 at credit 10 gives row 1. Otherwise payer 650 at credit 13 gives row 0, and payer 699 at credit 13 gives row 2. These nine early books identify the relay and receiver settings and still admit all three source settings. All the named payers are in lane 1.

| Relay row | First side 0 | First side 1 | First side 2 |
| --- | ---: | ---: | ---: |
| 0 | 18 | 21 | 21 |
| 1 | 20 | 20 | 23 |
| 2 | 15 | 18 | 18 |

At the credit in the table, **payer 699 means the source first paid side 2. Payer 650 means side 0 or 1.** The full book distinguishes all three source settings for two of the nine apparatus settings at credit 23. In 13 of the 27 preparations the book identifies the exact source setting. In the other 14 it leaves two possibilities. The universal decision about side 2 can still fail at credit 22. The observer has a definite answer by 23.

On the unmodified seed-1477 opening, 697 reads payers **650, 650** at credits 15 and 23, identifying source side **1**. On seed 1499 the corresponding readings are **699, 699**, identifying side **2**. Using those two fixed credit numbers on 64 other openings separates all three settings in just **7 of 64**. The three-station calculation, using the two locally measured apparatus settings, correctly predicts all 192 held payer pairs. Under the two seed-1477 controls, the fixed pair becomes 702,702 on reversing intake priority and 702,699 on increasing every working stock to 31, independently of the source setting. At stock 31 the entire receiver prefix agrees across all three source arms. [Original selection and frozen test](PLAN.md) · [All 64 openings, including unsuccessful transfers](records.json)

## A signed change at the relay on the same measurements

Move one of the existing units between relay (650,1) and (352,0), or leave both at stock four. The distant compensator lies at least 19 contacts from the receiver. The signed relay deviation is −1, 0 or +1 at constant total funding. Now let 650 contribute **one independently observable calibration**, its first actual paid side. Receiver 697 can recover the sign and the zero using at most two of its own receipts. There are 81 combinations of three source sides, three relay sides, three receiver sides and three deviations.

| First side recorded by 650 | Early receipt at 697 | Late receipt at 697 |
| --- | ---: | ---: |
| 0 | 13 | 16 |
| 1 | 7 | 10 |
| 2 | 10 | 13 |

If the early payer is 699, the deviation was −1. Otherwise a late payer of 699 gives zero, and a late payer of 650 gives +1. The table forecast all 81 native runs on an independently seeded background. The finite input bound covers arbitrary other starting doors. This comparison can be made from the two observers' dated books. It does not presume 697 already received 650's calibration message.

The change can fool the original fixed directional detector. With relay and receiver starting on sides 2 and 0, receiver 697 reads **699,699** both for source side 2 on ordinary stock and for source side 0 when one unit was removed from the relay. Its full receipt history and the relay calibration separate these cases. With an added unit, two source settings give the very same receiver book through credit 23. A signed preparation and a directional reading on the same equipment are measurable here. Electric charge carried by a freely moving body and polarization under a second analyzer are still open. [Native records and comparison](signed.json)

## Why a finite computation settles a complete-level reading

All four other input stations, (648,1), (649,1), (699,1) and (702,1), pay each of their three doors on each of their first nine visits. The monotone count proof works with just 85 physical homes. It bounds the number of payments forced on each door from the number of full turns. In the three relay-stock preparations the bound for each of the four stations reaches its exact capacity of 27. Receiver 697 has then recorded at least 24 receipts. Its relevant external inputs are thus fixed irrespective of all exterior hands. Enumerate the remaining three ready sides at each of the three interior registers. This gives every possible receiver book through credit 23. Changes to labels or report formatting cannot feed back on those payments under the specified bare rule. [Finite proof and later failures of the fixed-input condition](independent/README.md) · [Three-station enumeration](decoder.py)

The public C service independently runs on the actual physical registers out to a radius of 22 contacts. Alterations from a truncation can advance by at most one contact per half-service. The named readings are at most three contacts from the centre and use 18 half-services, so their entire past is local to the chart. The radius-23 check agrees. The chart has 760 physical homes within radius 22. The ordinary whole-level extension takes the collector residue and five-source placement from complete levels 0–5 and draws the initial hands in increasing physical register order. The selected region uses low physical home indices, so its canonical NumPy hand draws can be obtained exactly from a short prefix. This calculation certifies an early observation in a dense complete sphere. Its duration and boundary argument confer no claim about a complete stock-four settlement or late-time particles.

Replay in this directory with `python3 -I -B measure.py`, `python3 -I -B decoder.py`, `python3 -I -B signed.py` and `python3 -I -B independent/check.py`. The checks use Python 3.11 or later, NumPy and a C11 compiler available as `cc`.
