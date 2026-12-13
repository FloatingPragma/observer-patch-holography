# Which openings can the observers distinguish?

**Observer 0 receives initial home loads. A double at one home and a vacancy at the other can still lead to a quiet comparison.** At radius 13,952, this happens on 3,128,194 of 15,317,396 enrolled pairs with those two arrivals. There is a sharper prediction. When this is the first enrolled service at **both** homes, all 2,193,949 such pairs record a strict opening. That conclusion requires the two local service orders in addition to the home reports.

[Builder](census.py) · [Radius 2,582](census_2582.json) · [Radius 7,904](census_7904.json) · [Radius 13,952](census_13952.json) · [Held comparison](#what-observer-0-actually-heard-at-7905) · [Controls](census_test.py) · [Shared primary rule](../../../reciprocal_seam/SPEC.md) · [Release operation](../../SPEC.md)

## What arrives and what stays local

Observer 0 is the central receiver. Its own initial record defines its time zero. The journal gives each origin's native address, initial load, first arrival version and incoming slot. A supplier used its preceding version. These version numbers describe the receiver's record order. A contact rank orders service at the two ends, with no conversion to elapsed time or to an arrival version.

The builder checks every journal load against its origin and joins pairs by native slot, reverse slot and positive common rank. Count one pair from the home double to the home vacancy, requiring both owners inside the reporting core. The two home readings stay unchanged in the journal even if an earlier strict comparison has left one end with load one. At the **first** service of both ends neither load can yet have changed, so contrast two forces the strict rule. At a quiet service in this sample at least one local reading is already one. The join uses the local records. It does not say that the central receiver was sent the rank or the later outcome.

The paired service bytes carry the decision and both sharp loads in reversed order on the two ends. A strict result also requires mutual partner designations and two settled singles. On the matched sharp electric copy, shot 0, a nonzero transfer reads +3 at the original double and −3 at the vacancy in units of e/3. The record measures changes relative to the prepared link. Zero transfer also occurs on strict openings. Check the two local charge changes independently. Neither reading times a moving material object.

## Radius 2,582 replay

The [receipt](census_2582.json) binds the source files, receiver, supplier offsets and five examples to release `20261203-electric-seams-v1`, Level 202 seed `2026120202`, manifest SHA-256 `51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1`. There are 9,710,871 reported origins by central version 2,582 and 10,003,960 core owners. An absent origin means no arrival in this prefix.

| Enrolled home double–vacancy pairs | Both ends in core | Both home reports also received |
|---|---:|---:|
| All such pairs | 538,267 | 523,500 |
| Quiet contact | 110,291 | 107,236 |
| Strict, zero electric change | 213,804 | 207,971 |
| Strict, nonzero electric change | 214,172 | 208,293 |
| First at both ends, subset of strict | 77,240 | 74,985 |

Using only the home contrast as a predictor of a strict contact gives a false alarm on **20.48%** of the indicated journal-linked pairs. Among their 416,264 strict contacts the fraction with a nonzero electric write is **50.04%**. These are fractions of the archived records on this cut. Neither adjacent pairs nor nested radii are independent experimental repetitions.

For example, observer 0 receives the home loads from offsets 1430257879 and 1430257877 at versions 2321 and 2320. Their comparison at rank 20 reads a double and a single and stays quiet. The pair 1430257671 and 1430257669 also shows zero electric change, but both holders report the strict decision at rank 39. The pair 1430257965 and 1430257962 instead records opposite nonzero changes at rank 33. Add the full decimal base from the receipt to recover a native address. A row index alone is local to this cut.

## Independent terminal records

The separate booked terminal apparatus produced **54,813** third-receiver copies on these core openings. The source, original partner and a distinct receiver all lie inside the core. The builder checks the receiver's incoming byte against the source's raw and corrected bits, the original partner's held copy and the corresponding outward and returned electric records on their separate booking. Of the third-receiver comparisons 53,221 have all three home loads in the central prefix. The two corrected Z counts are 9,132 lower and 9,200 upper across the full 54,813, with other settings kept outside the Z denominator. Neither the terminal bits nor the electric readings are in the central arrival stream. The booking is an additional instrument. It is outside the census of spontaneous primary changes.

The [Collider catalogue](https://ldc.floatingpragma.ai/catalogue.html) groups contacts into face footprints. Its complete-component counts require the whole incident face construction inside the cut. This pair census only requires reciprocal core ends. At radius 2,582 it includes 427,976 strict contacts and lists 365 additional core halves with partners outside. The two selections can be compared by native offsets and slots. Counting a face shape as a distinct particle or treating an unreceived record as a zero would change the observable. A disjoint witness of a hidden partner requires its own inversion and alternatives. This census uses the original observers' records.

## Radius 7,904 and the next arrival prediction

The [full replay](census_7904.json) checks 91,149,110 origins through version 7,904 and 93,721,681 core owners on the same seed and release. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

| Enrolled home double–vacancy pairs | Both ends in core | Both home reports also received |
|---|---:|---:|
| All such pairs | 5,037,915 | 4,910,872 |
| Quiet contact | 1,028,465 | 1,002,720 |
| Strict, zero electric change | 2,006,862 | 1,956,306 |
| Strict, nonzero electric change | 2,002,588 | 1,951,846 |
| First at both ends, subset of strict | 723,691 | 704,335 |

At this radius the same home-only flag has a 20.42% false alarm fraction among positives. The nonzero fraction among the 3,908,152 journal-linked openings is 49.94%. The two reports at 1360003168 and 1371537552 lead to a quiet contact. Compare the strict zero at 1360003132 and 1360003126 with the strict transfer at 1360003235 and 1360003233. All six offsets have first arrivals. The booked third comparison has 514,812 local receipts, of which 502,048 have all three home reports in the prefix. Across all those local receipts Z reports 85,808 lower and 85,789 upper.

The [Collider nested-catalogue audit](https://ldc.floatingpragma.ai/LSS/data/discovery/nested-catalogues.json) independently accounts for 2 × 4,007,686 + 4,569 = 8,019,941 formed core halves and 514,581 + 231 = 514,812 third receipts, adding back the appropriate boundary stations. Its file SHA-256 is `df43aa73d5b47a06cd74279a0617265fd8ea910974f0ac98a2c2b0ba38a9ac28`. The matching checks at 2,582 give 2 × 427,361 + 1,595 = 856,317 and 54,765 + 48 = 54,813. A missing complete face does not imply a missing partner.

**Exactly 1,041 formed core halves have partners outside the core** at 7,904. Subtract twice the 4,009,450 reciprocal core openings from the formed core halves. This sharpens the [previous interval of 5 to 4,569](../../../reciprocal_seam/cosmology/particle-census-audit.md#stocks-pairs-and-deliveries). Subtract one charged and one neutral outcome per intact pair from the reported 4,009,968 and 4,009,973. The unmatched core endpoints comprise 518 charged and 523 neutral.

**Exactly 981 received origins have a formed partner still missing from the journal.** This uses a different denominator. The [separate electric audit](../../../reciprocal_seam/cosmology/defects.md#why-a-sealed-sphere-has-equal-charged-and-neutral-birth-counts) counts 3,908,637 charged and 3,908,648 neutral formed endpoints among heard-from origins. Removing the 3,908,152 complete pairs leaves 485 charged and 496 neutral.

A strict pair is mutually enrolled. Its two shortest routes to observer 0 can differ by at most one gateway. Each of these 981 heard-from origins must therefore have arrived at exactly 7,904. If the same preparation extends one further version, **all 981 missing partners must arrive at version 7,905**. This specifies a subset of the next arrivals. The old local shot predicts 496 charged and 485 neutral partners. The journal itself can check arrival and home load only. [Address targets](census_targets.json) · [Independent journal lookup](census_frontier.py)

## Radius 13,952 replay

The [expanded census](census_13952.json) checks 284,099,809 origins through version 13,952 against 292,008,385 reporting owners. The manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. All ten census input digests agree with the manifest. The report SHA-256 `377390ce111f13a9b758876d088f5c5915105320210db303b457ea71106f46b4` agrees with the worker's completion receipt. The boundary is still open.

| Enrolled home double–vacancy pairs | Both ends in core | Both home reports also received |
|---|---:|---:|
| All such pairs | 15,708,196 | 15,317,396 |
| Quiet contact | 3,206,826 | 3,128,194 |
| Strict, zero electric change | 6,253,198 | 6,096,910 |
| Strict, nonzero electric change | 6,248,172 | 6,092,292 |
| First at both ends, subset of strict | 2,254,025 | 2,193,949 |

Among the pairs whose two home loads arrive, the home-only prediction gives **20.42%** false alarms among positives. On the 12,189,202 confirmed openings, **49.98%** of the matched electric readings show a nonzero transfer. The complete core count gives 25,004,519 formed halves, or 12,501,370 pairs with both ends in the core plus 1,779 individual halves whose partners lie outside it.

**One comparison across three instruments.** Observer 0 hears a double from offset 1358954518 at version 9,575 and a vacancy from 1358954697 at 9,576. Those two holders report a strict service at rank 33. The matched electric copy records +3 and −3 in thirds of the charge unit. On a separate terminal booking from the same source, receiver 1358954519 records byte 16, the lower corrected Z outcome. Observer 0 heard that receiver's initial single at version 9,576. The terminal bit requires the receiver's own copy.

For a control, 1358954637 and 1358954634 report a quiet comparison despite the home contrast. At 1358954498 and 3523215361 a strict opening gives zero electric change. A zero alone cannot distinguish these cases. Across the core the third-receiver check finds 1,605,211 copies, with all three initial loads received in 1,565,431 cases. The full local Z subset has 268,164 lower and 267,069 upper outcomes.

## What the larger acquisition must reproduce

The [nested journal check](../../../reciprocal_seam/cloud/expanded_slice.py) restricts the larger journal to arrivals **through version 7,904**. It compares every original offset, ingress slot, first arrival version and load, with the same address base, central observer, seed and supplier mapping. This tests exactly the home stream. It does not compare electric or booked outcomes.

To check the corresponding local observations separately, join by absolute native address and slots. On the same certified preparation, [home draws, ballots and bookings](../../../reciprocal_seam/coupled/coupled_run.cpp) and [electric shot 0](../../../reciprocal_seam/coupled/electric_run.cpp) use native keys. For the pair counts labelled `journal_*`, restrict **both** ends to the old arrival prefix. For the all-homes third comparison require all three. For the unfiltered core counts use the original core mask and its native keys, also on the receiver if the comparison requires one. The matched contacts should preserve the two service decisions, order at each holder, electric shifts and booked copies. The absolute scheduling depth is a separate diagnostic. It depends on dependencies beyond the endpoints.

The radius 13,952 totals include new contacts. Core membership changes at the rim. A previously missing partner or receiver can enter the reporting core. Origins beyond the previous horizon can arrive. Counts, averages, row numbers, first examples, face coverage and footprint classifications across the full enlarged cut need no equality. An enlarged cut of the same seeded preparation gives a coverage test. Treating it as an independent shot would overstate the evidence.

## Reuse on another cut

Run from this directory with Python 3.10 or later and NumPy. The input is the run directory after the material files have been collected. The output is one compact `census.json` under a separate destination. Output examples follow block and slot order. All counts include the complete indicated selection.

    python3 -B census.py "$RUN_DIR" "$OUTPUT_DIR"

The reader checks the receipt and journal digest, reads compressed journal columns in blocks, and uses a four-byte lookup per buffered owner plus bounded scratch arrays and file-backed material tables. The full list of files and digests is in the receipt. If run before a manifest exists, the manifest field is null. Preserve the original input hashes and compare them to the final manifest before associating the summary with a published acquisition. The reader checks the producer's journal values and totals. It does not independently reconstruct the entire causal graph. The [tests](census_test.py) check block transitions, withheld arrivals, and failure on a changed home reading, inconsistent charge shift or altered third copy.

Primary repair is shared with the v3 reference. The catalogue alone supplies no v4 propagation. The [separate sharp-copy launch](follow.py) uses additional release assumptions. Keep its simulated predictions separate from these acquired records.

## Reproducing the held arrival test

[The first target file](census_targets.json) is pinned at SHA-256 `ee0277cf622be7f4cf7861231baa413df5a49ecdf692b111fb4f336d54df25c2`. It uses only the radius-7,904 receipt, its compressed journal and the local records from that acquisition. Among 23,099 arrivals at version 7,904, 1,955 belong to strict pairs. Of these, 974 partners arrived at version 7,903, none at 7,904, and 981 are missing from the prefix. Their home loads must be 512 vacancies and 469 doubles at the named addresses. There are 639 missing partners inside the old reporting core and 342 in its guard region. All lie inside the available old material array. Even a guard-region home load is a preparation reading fixed by address and seed. Electric outcomes come from matched local shot 0, independently of the receipt of a home load.

The strict list tests which partners arrive. The [supplier check](census_slots.py) predicts **every** newly heard home in the next journal version, using the old final arrivals, enrollment records and neighbouring preparations. Consider any enrolled neighbour of a final arrival. If the neighbour was absent from the earlier journal, its distance is greater than 7,904 but no greater than 7,905. Conversely every origin first heard at 7,905 has a shortest path through a final arrival. Take the union and remove repeats. For each new origin take the smallest ingress slot among all those predecessors, since the registered receiver chooses the lowest native slot among shortest routes. No absolute contact rank or later record enters this rule.

Sort all predicted arrivals by increasing native offset. For each, store the offset followed by 4 × ingress slot + home load as two little-endian unsigned 64-bit integers. Hash the concatenated bytes. The [supplier receipt](census_slots.json) retains that digest and the predecessor offsets and slots for each of the 981 held cases. Repeating with the enlarged journal uses only its central receipt and compressed stream. No new material array is required.

The forecast for version 7,905 contains **23,110 distinct arrivals**. The three expected ingress counts are 15,304, 5,047 and 2,759. The initial home counts for loads zero, one and two are 3,375, 16,557 and 3,178. The ordered-pair digest is `b0b66cf2b8e008494e5e45c33142f3f86e28a0827aa506cbc73add8006a8cc45`. Exchanging the ingress slots of two addresses can preserve both histograms and still fail this digest.

Of these predicted origins 7,262 have multiple predecessors on the old final version. Only one has predecessor paths through different receiver slots. The 981 strict targets include 482 with multiple predecessors. Their expected slots total 661, 223 and 97. Every target uses the same receiver slot as its strict partner, so these 981 readings alone cannot distinguish the minimum-slot rule from simply inheriting the partner's slot. The full forecast is pinned by the supplier receipt SHA-256 `b639f1c78349aa93cf8c802a9df62feb631703aa0d99a0d685c6a74cca75da56`.

From this directory run the following checks with `OLD` pointing to the radius-7,904 acquisition and `NEW` to the expanded run. The two preparation commands validate the forecasts against the old release. The verification commands write separate receipts after checking the unchanged prefix metadata, the journal digest and the newly received readings.

    python3 -B census_frontier.py prepare "$OLD"
    python3 -B census_slots.py prepare "$OLD"
    python3 -B census_frontier.py verify "$NEW" --output census_verified.json
    python3 -B census_slots.py verify "$NEW" --output census_slots_verified.json

## What observer 0 actually heard at 7,905

**All 981 missing partners arrived at version 7,905. The full set of 23,110 arrivals also matched.** The address list at `5472bfa1b` and supplier digest at `6c11a04e3` used the earlier acquisition and were pinned before checking the expanded journal. The expansion was already underway. These are predictions on a withheld continuation of one seeded construction.

* The [target lookup](census_verified.json) checks the earlier 981 origins again and finds 512 vacancies and 469 doubles at their partner addresses. All 981 arrive through the predicted slots, with 661, 223 and 97 in slots zero, one and two. For instance, the home double at offset 1360088415 arrived through slot two at 7,904. Its partner at 1360088413 arrived through that slot one version later with a vacancy.
* The [whole-version lookup](census_slots_verified.json) reproduces the ordered digest above, including each offset, load and ingress. The acquisition also reports that all 91,149,110 earlier journal rows match. These checks read initial home reports. They cannot determine the electric outcome at a newly heard home.

A [closer look at the one tie](census_tie.py) distinguishes two supplier conventions. On the old front the neighbours of offset 1396910893 include 1396910885 heard through slot two and 1396910890 through slot one. The new home double arrived through **slot one**. Replacing this with the higher of those two slots preserves every load and address but changes the ingress counts to 15,304, 5,046 and 2,760 and fails the ordered digest. This is a retrospective inspection of the pinned comparison. Run `python3 -B census_tie.py "$NEW"` to repeat it. The tie check reads the two journal versions. The adjacency and uniqueness of the cross-slot tie come from the earlier enrollment scan.
