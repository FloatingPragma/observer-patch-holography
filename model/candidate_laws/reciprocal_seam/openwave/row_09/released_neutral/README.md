# Row 09 · A charge-0 product at every unbooked conversion of a double beside a vacancy

**Pass on the pre-registered criteria. The record proposes Partial for row 09 on the clause "charge-0 state released in a decay", read as far as the birth seam. It proposes that Open stands for row 24. The expected OpenWave mark of both rows is 🚧.** The complete Level 1 sphere of the registered run holds 3 strict seams in its primary gateway batch. At each one the owner P of a prepared double and the owner V of a prepared vacancy record the loads (2, 0) before the law's own service and (1, 1) after it, with no booking between. With probability 1/2 V records an occupied stock with no change of its closed cut, and P keeps its cut reading. With probability 1/2 a charge of −e crosses the seam to V, and the stock left at P reads zero through the declared charge table. All 102 quiet seams of the sphere return every input unchanged. These readings follow from the write rule and the charge table of the specification, so they are declared readings. Lightness is not read, and no service of the law carries the neutral product beyond its birth seam.

**Audit.** An [independent audit of 10 December 2026](../../AUDIT_20261210.md#audits-of-the-proposals-for-rows-02-and-09) confirms the numbers and finds that no criterion of this record can fail on a kernel that implements the specification: the record is a custody check of the archive together with one constant of the write rule, shown once per seam. The charge zero is the declared table alone; under another table the same write reads two halves with identical load and collar records, and no changed table is among the controls. The audit reads the row as Partial by parity with rows 12 and 19 and by no merit of this record. Rows 08, 09, 19 and 24 read the same strict birth, and one adjudication of the four decides their grades. The recorded grade of row 09 is unchanged until it reports.

[Pre-registration](prereg.json) · [Receipt](released-neutral.json) · [Reader](released_neutral.py) · [Tests](test_released_neutral.py) · [Row 9 record](../README.md) · [Solution sheet of row 9](../../solutions/row_09.md) · [Solution sheet of row 24](../../solutions/row_24.md) · [Audit of 10 December 2026](../../AUDIT_20261210.md)

## Question

The test of row 09 reads "light charge-0 states released in decays" ([`MODELS.md` at `43a8491`](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#simplest-test-per-criterion)). It has three clauses: a charge-0 state, its release in a decay, and its lightness. The audit of 10 December graded the row Open: the zero is a table entry, the outputs follow from the write rule, lightness is unreadable, and no ordinary service moves the neutral. The same audit holds row 12 at Partial on a table charge read by closed cuts, row 19 at Partial on the neutral partner of a strict birth with two of the three words of its clause, and row 08 at Partial on the strict contact read against a chosen reference.

This record asks one question of the registered law. Do named observers record a conversion with these parts: a configuration on record before a service, the law's own unbooked service, the certain disappearance of that configuration, and two persistent load-one products of which one shows no electric reading against the vacuum? It then reads the three clauses of row 09 and the four clauses of row 24 against the records on file.

## Observers and readings

The object is the complete Level 1 sphere of 80 owners, seed 2026120113, release `20261203-electric-seams-v1`. The [run manifest](../../../runs/manifest.json) has SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a` and the archive `level1-seed2026120113.npz` has SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. The complete Level 2, 3 and 4 spheres of the same seed are read with the same criteria as a replication.

- **P** is the owner that holds the prepared load two at a strict seam. It reads its own sharp load before and after the service and the closed cut around itself: the sum of the outward flux changes of its mutually enrolled seams from the prepared seam values.
- **V** is the owner that holds the prepared load zero at the same seam. It reads the same two quantities.
- **The pair cut** closes around P and V together.
- **Third owners** are the owners that completed another service with P or V. The gateway receipt of each holds the sharp load of its peer at that service.
- **Order, no duration.** The Book depth orders the services of one owner. No depth is read as a time.

The reader takes the exact terms of the registered service (`repair_terms` of the [electric rule](../../../electric.py), which calls the registered charged write) and carries the flux on the registered `ElectricField` over all mutually enrolled seams of the archive. A probability is the sum over the collar coin of the squared amplitudes. The services are replayed in ascending Book depth, and every receipt has to agree with the replayed loads. A quiet service is evaluated on every pair of basis labels consistent with its two loads. The reader blanks every field of the booked terminal comparison after it has checked the archive hashes, so no booking enters a reading.

Two pieces are declared and are named as such in every statement below. The [specification](../../../SPEC.md#electric-seams) writes the strict branch, and it writes the charge table (0, 1, 1, 1, 0, −3, −3) in thirds of e. The registered terms set the flux change of a seam to the table difference of the labels. A cut is computed from seam flux alone, and the sum "prepared table value plus cut change" uses the table once more.

## Criteria

The [pre-registration](prereg.json) was written before any reading of this experiment was computed. Its SHA-256 is `87b4fe519808ed4f1227d897d402bb2114a3a9c9e8fc05a625a3cac56aa52bb4`; the reader holds it and stops on another text. It lists what was known beforehand from the filed records: the 3 strict seams of Level 1, the 20 formations of Level 2 and the fact that a kernel which implements the specification fixes the readings of K2 to K5.

| Name | Criterion |
| --- | --- |
| K1 | The primary gateway batch of Level 1 holds at least one strict seam, and no field of the booked comparison is read. |
| K2 | At every strict seam both receipts read the loads (2, 0), equal to the prepared loads. After the service load two at P and load zero at V have probability 0, and the settled record reads (1, 1). |
| K3 | At every strict seam the joint record (load and cut change at P; load and cut change at V; pair cut) is (1, 0; 1, 0; 0) with probability 1/2 and (1, +e; 1, −e; 0) with probability 1/2. With the table values of the prepared stocks added, each branch holds one product of charge 0 and one of charge −e. |
| K4 | The branch in which V records an occupied stock with no change of its cut, while P keeps its cut reading, has probability exactly 1/2. |
| K5 | Every later completed service at P or V returns both weak labels unchanged with no flux change. No owner settles at load two without a prepared double, and no mutually enrolled seam of the settled record holds (2, 0). |

The outcomes that count against the row were fixed beforehand: a sphere with no unbooked conversion, a configuration (2, 0) that survives its completed service, a branch of positive probability with no occupied product of zero reading, probability 0 for the arrival at V, a product altered by a later service of the law, or the record of a release at a stable input.

## Result

One exact output record serves every strict seam of the four spheres. The receipt holds it in thirds of e.

| Branch | P: load, cut change | V: load, cut change | Pair cut change | Probability | Charges through the table (P, V) |
| --- | --- | --- | ---: | ---: | --- |
| Neutral product at V | 1, 0 | 1, 0 | 0 | 1/2 | −e, 0 |
| Neutral product at P | 1, +e | 1, −e | 0 | 1/2 | 0, −e |

| Reading | Level 1 | Level 2 | Level 3 | Level 4 |
| --- | ---: | ---: | ---: | ---: |
| Owners | 80 | 320 | 1,280 | 5,120 |
| Mutually enrolled seams | 105 | 411 | 1,671 | 6,789 |
| Strict seams of the primary batch (K1) | 3 | 20 | 61 | 218 |
| Strict seams with receipts (2, 0), probability 0 of a repeat and settled loads (1, 1) (K2) | 3 | 20 | 61 | 218 |
| Strict seams with the exact record above (K3, K4) | 3 | 20 | 61 | 218 |
| Later services at a product owner, each unchanged (K5) | 2 | 39 | 118 | 396 |
| Owners settled at load two without a prepared double (K5) | 0 | 0 | 0 | 0 |
| Quiet seams, each unchanged on every label pair (C1) | 102 | 391 | 1,610 | 6,571 |
| Label pairs evaluated on the quiet seams (C1) | 1,540 | 5,989 | 25,322 | 103,199 |
| Quiet seams with a vacant end, none with an arrival (C1) | 26 | 88 | 330 | 1,366 |
| Pairs (2, 0) in the settled record on mutually enrolled seams (C2) | 0 | 0 | 0 | 0 |
| Pairs (2, 0) in the settled record on gateways without mutual enrollment (C2) | 1 | 0 | 4 | 19 |
| Quiet seams with a single beside a vacancy, each flagged under the unguarded write (C3) | 22 | 80 | 304 | 1,278 |
| Native shot 0: neutral at V, neutral at P (C5) | 3, 0 | 8, 12 | 28, 33 | 102, 116 |

K1 to K5 hold on Level 1 and on each replication level. The three strict seams of Level 1 join the owners 25 and 66 at Book depth 8, 10 and 11 at depth 32, and 1 and 3 at depth 36, with P named first.

Reported without a criterion:

| Reading | Level 1 | Level 2 | Level 3 | Level 4 |
| --- | ---: | ---: | ---: | ---: |
| Prepared doubles | 12 | 48 | 181 | 729 |
| Prepared doubles that take part in a strict write | 3 | 20 | 61 | 218 |
| Prepared doubles that settle at load two | 9 | 28 | 120 | 511 |
| Gateways with prepared loads (2, 0): strict | 3 | 20 | 61 | 218 |
| Gateways with prepared loads (2, 0): quiet at service time, one end changed earlier | 1 | 8 | 21 | 59 |
| Gateways with prepared loads (2, 0): without mutual enrollment | 1 | 1 | 9 | 35 |
| Earlier receipts of third owners that read the load two of a later P | 4 | 14 | 49 | 201 |
| Earlier receipts of third owners that read the load zero of a later V | 5 | 18 | 43 | 177 |
| Later receipts of third owners that read the load one of a product | 2 | 39 | 118 | 396 |
| Third-owner receipts with any other reading | 0 | 0 | 0 | 0 |

## Controls

- **C1, stable inputs release nothing: holds.** Every quiet seam returns every pair of basis labels with amplitude one and no flux change. At a quiet seam with a vacant end the vacancy's owner records load zero and no change of its cut. The test file replaces the quiet service by a full exchange on a single beside a vacancy, and the control then fails on 22 seams of Level 1.
- **C2, withheld service: holds, with instances on three spheres.** No mutually enrolled seam of a settled record holds the loads (2, 0). On gateways without mutual enrollment the pair (2, 0) stays in the settled record: 1 on Level 1, 4 on Level 3 and 19 on Level 4. Level 2 has no instance, and the withhold column of the [flux daughter receipt](../flux-daughter.json) carries the control there.
- **C3, the reader separates the alternatives: holds.** The owner of a vacancy can hold four records of (load, cut change): nothing (0, 0), a neutral single (1, 0), a charged single (1, −e) and a whole double (2, −e). The registered service on a double returns the second and third with probability 1/2 each. The booked full exchange in its place returns the fourth with probability one at every strict seam. The registered service on a single beside a vacancy returns the first. The [unguarded write](../../../../../experiments/joined_seam/replay.py) on a single beside a vacancy returns an arrival with probability 1/2, on every one of the quiet seams counted above.
- **C4, the cut reads flux and no label: holds.** The registered terms give a Gauss comparison of zero at both owners in both branches. The output labels of the second branch planted without their flux give −e at P and +e at V.
- **C5, custody of the native cohort: holds.** At every strict seam the archive's sharp electric shot 0 is one of the two branches, with reciprocal signs at the two owners, and every quiet seam reads zero. On Level 2 it gives the 12 and 8 of the [flux daughter record](../FLUX_DAUGHTER.md). The archive is written by a kernel of the same specification, so this is a check of custody and no second reading.

## What the result decides for row 09

| Clause | What the records show | Standing |
| --- | --- | --- |
| A charge-0 state | A load-one stock is present after every strict service whose owner's closed cut reads zero: with no change against the vacancy it replaced at V, or with the change +e from the table value −e of the double at P. It keeps load and reading at every later service of the law. | Shown through the declared table. No state of the upper weak stock lacks the zero. |
| Released in a decay: the conversion | The configuration (2, 0) is on record before the service, in the receipts of P and V and in earlier receipts of third owners. The law's own service removes it with probability one, with no booking, and it never forms again. A gateway without mutual enrollment keeps it. | Shown as an event of the registered process on a prepared configuration. |
| Released in a decay: the release | With probability 1/2 the owner V, who held the vacuum reading, records the neutral stock. With probability 1/2 the neutral stays at P and the charge crosses to V. Third owners read load one at a product in later receipts and read no charge of it. | Shown across the birth seam. Not shown beyond it: an ordinary contact leaves an upper stock in place ([`upper_stays_left`](../NeutralRelease.lean#L18)), and a delivery to a third owner is a booked exchange. |
| Released in a decay: the parent | The double is stable beside every occupied peer: 9 of the 12 prepared doubles of Level 1 settle at load two. The sealed preparation writes the configuration, and no service forms it. No rest energy and no lifetime on a calibrated clock is read. | Not shown. Reading the conversion as the decay of a particle is an identification. |
| Light | The records fix the sum of the two products' energy offsets and no share: 1/1000 and 1/2 give identical records ([`fixed_parent_distinct_neutral`](../NeutralRelease.lean#L44)). The commissioned chamber readings depend on the receiver's background ([daughter chamber](../DAUGHTER_CHAMBER.md)). | Not shown, and unreadable on the native records. |

**The record proposes Partial**, carried by one clause, the charge-0 state among the two products of the law's own unbooked conversion, and by one receipt, [`released-neutral.json`](released-neutral.json). The grade rule was fixed in the pre-registration. An independent audit decides the grade.

**The case for Partial.** The threshold is the one the audit applies elsewhere. Row 19 holds Partial on the same neutral partner with the words "stable" and "neutral" shown and "massive" open ([neutral partner](../../row_19/NEUTRAL_PARTNER.md)); here "charge-0" and "product of a conversion" are shown and "light" is open. Row 12 holds Partial on a table charge read by closed cuts, which is the reader of this record. Row 08 holds Partial on the same strict contact read against a chosen reference ([native channel](../../row_08/NATIVE_CHANNEL.md)); this record chooses no reference beyond the vacuum reading and the declared table. The measured part depends on the property the row names: the reader returns a different record for the charged product, for a stable input and for each changed law. The registered preparation and enrollment select the seams, and nothing is placed.

**The case against.** Four objections stand.

1. The zero is a table entry and the outputs are the write rule. For a kernel that implements the specification K2 to K5 cannot come out otherwise, so the run is a statement of completeness and custody on the complete spheres. The audit gives the same sentence for row 12 and keeps Partial there; it decides the mark.
2. "Decay" is an identification. What converts is a prepared pair across one seam, once, in the first batch. The double by itself is stable, and no parent carries a rest energy or a lifetime.
3. The release reaches V alone, a party to the service, in half of the weight. No observer outside the pair records the neutral's charge reading under the law's own services. The audit found that the booked arrival at owner 123 of the earlier sheet reads load 0 to 0 in the archive.
4. The measured part is the same for a light and a heavy neutral. An auditor who takes lightness and a free release as the properties that make the state a neutrino applies the test that sent row 22 to Open and keeps Open.

The expected OpenWave mark is 🚧 on either grade: the reading is fixed by declared pieces, and the process returns it in every state.

## Row 24

The test of row 24 reads "μ relaxes to e + neutral ejecta". Its clauses are read on the same records. No reading of this experiment bears on the clause that separates the row from row 09.

| Clause | What the records show | Standing |
| --- | --- | --- |
| A heavier charged parent | P reads load two, and the declared table gives the double −e. The offset of the double exceeds that of the lower single by the neutral's share ε, and [`primary_sum`](../NeutralRelease.lean#L31) holds for every rational ε, zero and negative values included. The [family-label test](../../premises/family_label/README.md) finds one rate class. | A charged parent is shown through the table. That it is heavier, or a second charged branch, is not shown and is unreadable on the native records. |
| Relaxation without a drive | The conversion is certain at the completed service of the seam and takes no booking. The squared-load score of the two owners falls from 4 to 2 ([`NeutralSingle.lean`](../../row_19/NeutralSingle.lean)). Each gateway is served once, so no survival record on a clock exists. No energy on a registered meter falls. | The event is shown. A relaxation in energy and a lifetime are not. |
| The charged product | One product reads load one and −e through the table. | Shown through the table. No electron rate class is identified. |
| Neutral ejecta | One product reads load one and zero. On ordinary operations each conversion makes exactly one neutral per charged product ([solution sheet](../../solutions/row_24.md), link 4). | One neutral is shown through the table. |

**The record proposes that Open stands.** The strongest argument for Partial counts clauses: a charged parent, an undriven conversion, a charged product of the same charge and a neutral product are on record at 3 of 3 strict seams, and row 19 holds Partial with one word of its clause open. The argument does not carry, for one reason. The part that is shown is the observable of row 09. The property that row 24 names, a parent identified as a heavier charged branch, is unread, and the measured conversion is the same whether the parent is heavier than, equal to or lighter than its charged product. That is the test that sent rows 14 and 22 to Open. The count of one neutral per charged product also differs from the two neutral products of the muon. The expected OpenWave mark is 🚧.

## What is not addressed

- Lightness, against the charged partner or against the vacuum. The two readings that would decide it are named in the [solution sheet](../../solutions/row_09.md): an upper-versus-lower energy difference on the same pair, or a recoil on one mass shell.
- A release beyond the birth seam under the law's own services, and an independent detector of the neutral outside the pair.
- A rest energy, a lifetime or a species identity of the consumed configuration.
- A requirement that forces the charge table, or a state of the law that lacks the zero. One of these would move the expected mark.
- The coherent pair. The readings are those of a sharp flux read; before it the two ends share one weak singlet with the flux of their seam.
- Seeds other than 2026120113 and the Level 202 slices. The [neutral partner record](../../row_19/NEUTRAL_PARTNER.md) holds the custody counts of the Level 202 run.

## Replay

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_09.released_neutral.released_neutral --verify
python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_09/released_neutral/test_released_neutral.py
```

The first command recomputes all four levels, compares them with the receipt and writes nothing; it takes about one minute on one thread. The 12 tests take about one second: they recompute Levels 1 and 2, run the reader on a sphere of four owners with a planted survivor, and fail the quiet control and the custody check on altered inputs. The existing receipts that this record cites replay with:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_09.flux_daughter --verify
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.transport.census --verify
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_08.native_channel --verify
```
