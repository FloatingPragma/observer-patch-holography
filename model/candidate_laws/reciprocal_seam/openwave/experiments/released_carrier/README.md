# Which launch can the receivers certify?

**Twelve remote observers can reconstruct a signed collective writing at three hidden launch sites.** Six see the later response and six first check the background. Their records distinguish all 27 possible load words, including all seven at a common total load and charge. The same process cannot pass a hidden change of a stock's colour at fixed load. The collective reading travels by a sequence of local reactions.

[Initial design](DESIGN.md) · [Follow-up design](WITNESSES.md) · [Finite proof](PROOF.md) · [Readings](readings.json) · [Independent review](AUDIT.md)

## How they tell

Imagine two stations set to react if left alone. A launch consumes one partner before the two meet. The other station now keeps what it already had. Its quiet reading tells the observers which reaction was prevented. Another station checking the partner just beforehand can rule out a false arrival caused by a different preparation.

Use the enrolled Level 1 contacts of release `20261203-electric-seams-v1`, seed 2026120113. These are commissioned sharp replicas with a prepared background. The archived home draw was used for the replay check. The apparatus changes the home stocks, leaving the law, ballots and enrollment fixed. Every release runs all 105 mutually enrolled services. No one books a subsequent displacement or supplies a trigger after release. The receiving observer classifies its designated contact on its own record and the observers compare those reports later. Their joint decoder requires that comparison. This is a logical trigger. Neither comparison depth nor contact count is a measured duration or a physical distance.

On each geometry three launch sites A, B and C start as upper, upper and lower weak singles. To send A+ replace A by a double and C by a vacancy. To send A− reverse that assignment. Do the same for B. Two further checks put the extremes on A and B with an upper single at C. Each message keeps the launch load at three and charge at −e. The full preparation has load 80 and charge zero, including 21 balancing colour spectators. Of the 27 sharp load words, the other twenty test the general information bound with the total left unrestricted. All electrical comparisons here use changes from each link's preparation, with no assignment of an absolute field.

The terminal pairs report in the order A, B, C. A 1 means a quiet contact with the designated partner and a 0 means a fresh pair. The raw guard publishes just that decision. The [sharp record format](../../../coupled/row_schema.json#L46-L50) also reconstructs incoming loads from the preparation and earlier records. See the [native writer](../../../coupled/coupled_run.cpp#L132-L145) and [reciprocity checks](../../../engine.py#L42-L60). The decoder receives no launch report, launch collar, absolute field, or name of the chosen label. It uses only enrolled comparisons.

| Writing | Initial loads | Terminal quiet bits |
| --- | --- | --- |
| Idle | 111 | 00 00 00 |
| A+ | 210 | 10 00 01 |
| A− | 012 | 01 00 10 |
| B+ | 120 | 00 10 01 |
| B− | 102 | 00 01 10 |
| A high and B low | 201 | 10 01 00 |
| A low and B high | 021 | 01 10 00 |

## First test with only the terminals

Sources 7, 9 and 37 occupy a support of enrolled diameter three. The six terminals are 0, 2, 20, 10, 38 and 79, all at least two enrolled contacts from any source. Five have a further quiet comparison with a spectator confirming the retained reading. Both assays here exhaust all 343 sharp three-stock assignments. The two extra balanced writings between A and B were absent from the first five-label selection. Their load codes were explored on the same archive. They give no independent sample.

Each single false or missing terminal birth invalidates the balanced code, all 42 one-bit changes. A separate preparation control tried all 852 load-changing two-owner replacements outside the three sources that preserve the idle load and charge, counting distinct load choices per pair. All 25 on enrolled links missed the four active labels. Seven replacements on other pairs precisely reproduced an active terminal history. In particular, replace the two selected intermediates with one upper and one lower single. Leave the launch idle. All six terminal books, down to the comparison with each peer, agree with the indicated writing. A controlled code alone is insufficient to identify a launch in an unknown background.

## Second test with independent prior readings

We then sought a geometry where the hidden contact is the **only** opportunity to change the intermediate between two distant readings. The enrolled diameter of the three sources here is eight. The geometry is less compact and the prior observers are essential.

| Arm | Source | Earlier observer | Intermediate | Terminal |
| --- | ---: | ---: | ---: | ---: |
| A+ | 18 | 25 | 1 | 3 |
| A− | 18 | 66 | 28 | 31 |
| B+ | 63 | 26 | 60 | 42 |
| B− | 63 | 22 | 61 | 41 |
| C+ | 78 | 9 | 37 | 39 |
| C− | 78 | 76 | 79 | 77 |

Each earlier observer has the intermediate's certified sharp home load at its first enrolled contact and records a quiet decision. This independent background report is additional information. Each terminal needs only its **own** incoming extreme and its raw decision. Its reconstructed peer load after the hidden contact is redundant. None of the twelve observers is a source neighbor. With these reports and the known contact order, any accepted word specifies the original source loads even if the exterior preparation is arbitrary. Other preparations can cause refusals. Of 4,374 local assignments across the two possible source orders, each accepted full signature forces its intended label. The idle-launch counterfeits still reproduce the terminal books. Every active counterfeit fails the earlier check. Three terminals have a further spectator confirmation.

Two controls locate exactly what the inference spends. Suppress all peer loads, including the earlier home report, and a source single can appear as either extreme. Allow an extra unrecorded reaction between readings and a fresh birth can forge either sign. Hence the result requires the certified sharp background and calibrated completeness of the order. Coarse contrast flags alone are insufficient.

## What remains open

[An upper bound](PROOF.md) explains the separation. Any compact stock preparation reaches these receivers through a classical load word when source stocks and incident collars stay behind and no outside register already carries the writing. The two codes attain that bound. A phase between different words gives the same remote probabilities. For three equal-charge colours at owner 9 the registered services leave receiver 20 with an upper weak single in every case. Its decoded comparison with a maximally entangled reference scores 1/9. Replacing the services by full exchanges carries the colour through 6 to 20 and gives 1. This last control changes the process.

A repeated sweep over the surviving loads makes no further strict reaction. The law identifies a finite collective disturbance, including its sign and origin. A relay of local reactions still reproduces every receiving report. This leaves free stock transport and its calibrated persistence on 04, rest energy and recoil on 02 and 14, a self-sustaining frequency on 03, an effective strength on 23 and mass dispersion on 30 open on this route. The comparison does not grade other evidence on these rows.

## Reproduction

From this directory with the repository Python environment active, run

```sh
python -B measure.py
python -B -m unittest -v test_released_carrier
```

The first command replays the stored Level 1 enrollment, all 210 enrolled endpoint inputs and decisions and all 80 final loads, then checks the receipt. The manifest and archive SHA-256 values are recorded in [the design](DESIGN.md) and in the receipt. The manifest was checked at the mounted release. Offline replay needs only the local archive. The optional fifth check requires Node and the sibling Collider checkout. It independently reads all 49 repair and 49 exchange columns from the compiled [kernel checker](check_kernel.mjs) and compares stocks, amplitudes, coins, collars and signed changes. The measured witness is a finite consequence of these services on changed preparations. There was no new universe run.
