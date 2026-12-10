# Row 02 · The state the primary service selects, and what it carries for the row

**Row 02 stays Open, with an expected OpenWave mark of 🚧.** This record asked whether the first clause of the test, shown alone, carries a Partial, and an [independent audit of 10 December 2026](../../AUDIT_20261210.md#audits-of-the-proposals-for-rows-02-and-09) decided that it carries none: the census is a custody check of the kernel that applies the guard, and its records are the same for every value of the rest energy. The registered primary service turns every served contact of a double with a vacancy into two weak load-one stocks, one reading −e and one reading 0, and returns every load-one stock to its owner at every later served contact with zero current. On the Level 202 core this holds on 577,724 of 577,724 such contacts and on 16,641,154 of 16,641,154 served seams with a load-one endpoint. No energy of that state is read on the registered law, and the one second quantity on file cannot fail. The [audit of 10 December](../../AUDIT_20261210.md) read the same facts as Open. An independent audit decides between the two readings, which the section [Does the first clause carry a Partial?](#does-the-first-clause-carry-a-partial) sets side by side.

Law: Reciprocal Seam ([specification](../../../SPEC.md)), release `20261203-electric-seams-v1`. Criteria and controls were written before the census ran: [prereg.json](prereg.json). Every number of the census below stands in [receipt.json](receipt.json).

## Question

The test of row 02 reads: "a localized state the dynamics selects, set to 511 keV by one anchor; validated when a second quantity fixed by that anchor agrees with measurement" ([`MODELS.md` at `43a8491`](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L102)). The audit line of the row reads: "Selection holds on the process (577,724 births, no settled single moves). Every energy number is read on a commissioned apparatus or a supplied mode. The two-copy ratio cannot fail."

Three questions follow.

1. What do observers record where the audit says that selection holds: which state, by which registered process, against which alternatives, and does a state exist that the dynamics does not select?
2. Is any energy of the selected state read on the registered law?
3. Does the first clause, shown alone, carry a Partial at the threshold that the audit applied to rows 12, 14, 19 and 22?

## The row's observable as readings of named observers

| Clause | Observers and what each reads | Record | Standing |
| --- | --- | --- | --- |
| 1. A localized state the dynamics selects | The two owners of a seam read, in their gateway receipts, their own load, the peer's load and the kind of the service, and each reads the signed flux of the seam in thirds of e. The peers of the owner's later services read the same. The owner's dependency depth orders its services and is no elapsed time. | This census, the [earlier census](../electric_localization/README.md), `services_keep_single` in [`FreeBodyCensus.lean`](../../premises/free_body/FreeBodyCensus.lean), `quiet_history` in [`WeakRelease.lean`](../../row_04/WeakRelease.lean) | Shown on the registered primary service, with the limits L1 to L3 below |
| 2. Set to 511 keV by one anchor | A weighing observer reads an energy of that same state against a named reference in native units: a work on its meter, or a phase per record of its own clock. The anchor then fixes the keV per native unit. | Every energy number on file is read on a commissioned apparatus or a supplied mode ([clause 2](#clause-2-no-energy-of-the-selected-state-is-read-on-the-registered-law)) | Open |
| 3. A second quantity fixed by the anchor agrees with measurement | The same observers predict a second reading of that state from the anchor and compare it with a laboratory value. | One two-copy comparison on a commissioned compact mode, which holds for every energy per unit of load ([clause 3](#clause-3-the-second-quantity)) | Open |

## The census: observers, reader and criteria

**Objects.** (a) The completed native comparison `electric.repair_terms` of the [registered law](../../../electric.py) on all 49 ordered pairs of the seven stock labels. (b) The archived run `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`: the reporting core of 13,504,501 owners, every seam whose two endpoints are core owners. (c) The complete Level 1 and Level 2 spheres of seed 2026120113, manifests `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`.

**Observers and readings.** For each seam its two owners: own load and peer load at service time, kind of service (quiet, strict, abstained) and agreed depth from the gateway receipt, and the signed primary flux. For each owner: prepared load, settled load, payload class (prepared code stock or formed weak half), the slot of its strict partner, prepared and settled sharp charge ([row schema](../../../coupled/row_schema.json)).

**Reader.** One vectorized pass, after the SHA-256 of each input is compared with the run manifest ([selection_census.py](selection_census.py)).

**Criteria, fixed beforehand.**

- **T, law table.** The inputs that the service does not return with probability one are exactly (vacancy, double) and (double, vacancy), and every outcome of these holds one weak upper and one weak lower stock.
- **P1, formation.** The run holds a strict seam. On every strict seam both receipts read the loads {2, 0}, both endpoints settle at load one as formed weak halves that name each other, the settled charges are {−3, 0} thirds, and the two flux readings are opposite and equal each endpoint's charge change.
- **P2, a state that is not selected.** Every served seam whose receipts read {2, 0} is strict, and no served seam has settled loads {2, 0}.
- **P3, localization.** Every served seam with an endpoint that reads its own load as one is quiet with zero flux at both ends. Every owner that reads its own load as one settles at load one. Every owner prepared at load one settles as a prepared single.
- **P4, shared record.** The two receipts of every seam mirror each other in kind, depth and loads.

A violation of P1 to P4 on the Level 202 core, a law table that returns all 49 inputs, or a run with no strict seam counts against the clause. The audit finds that none of the three can occur on a kernel that implements the specification, so the criteria P1 to P4 confirm custody and test no outcome.

## Result

All criteria pass on the three runs.

**Law table, 49 ordered inputs.**

| Operation | Returned with probability one | Changed | Changed inputs that hold a load-one stock |
| --- | ---: | ---: | ---: |
| Registered service | 47 | 2 | 0 |
| K1, write withheld | 49 | 0 | 0 |
| K2, guard removed (`charged_write` on every input) | 27 | 22 | 20 |
| K3, full exchange (`swap_term`) | 7 | 42 | 40 |

The registered service changes (vacancy, double) and (double, vacancy), each with repeat probability 0, into weak upper beside weak lower and weak lower beside weak upper with probability 1/2 each. With the guard removed a load-one stock beside a vacancy or a double changes owner with probability 1/2. Under the full exchange it changes owner with probability 1.

**Census of the gateway receipts.**

| Reading | Level 1 | Level 2 | Level 202 core |
| --- | ---: | ---: | ---: |
| Owners | 80 | 320 | 13,504,501 |
| Seams | 120 | 480 | 20,250,000 |
| Quiet, strict, abstained seams | 102, 3, 15 | 391, 20, 69 | 17,217,922, 577,724, 2,454,354 |
| P1: strict seams, violations | 3, 0 | 20, 0 | 577,724, 0 |
| P2: strict seams with service loads {2, 0} | 3 | 20 | 577,724 |
| P2: quiet seams with service loads {2, 0} | 0 | 0 | 0 |
| P2: served seams with settled loads {2, 0} | 0 | 0 | 0 |
| P3: served seams with an endpoint reading own load one, violations | 96, 0 | 373, 0 | 16,641,154, 0 |
| P3: owners reading own load one, of these settled at another load | 58, 0 | 249, 0 | 10,390,490, 0 |
| P3: owners prepared at load one, of these settled otherwise | 56, 0 | 223, 0 | 9,647,286, 0 |
| P4: seams whose receipts do not mirror | 0 | 0 | 0 |
| L4: charged endpoint is the former vacancy | 0 of 3 | 12 of 20 | 288,965 of 577,724, z = 0.271 against 1/2 |
| Later services at charged and at neutral formed halves with the partner in the core | 2, 0 | 20, 19 | 546,053, 545,448 |

Every strict seam reads the loads 0 and 2, and no quiet seam does: quiet seams read 0-0, 0-1, 1-1, 1-2 and 2-2 only (Level 202 core: 288,334, 3,383,939, 9,876,996, 3,380,219 and 288,434).

**Limits, reported as pre-registered.**

| Limit | Level 1 | Level 2 | Level 202 core |
| --- | ---: | ---: | ---: |
| Prepared loads zero, one, two | 12, 56, 12 | 49, 223, 48 | 1,929,278, 9,647,286, 1,927,937 |
| Settled loads zero, one, two | 9, 62, 9 | 29, 263, 28 | 1,351,352, 10,803,146, 1,350,003 |
| L1: owners settled at load two, each reading −3 thirds | 9 | 28 | 1,350,003 |
| L2: abstained seams with settled loads {2, 0} | 1 | 0 | 62,374 |
| L3: settled at load one as prepared code stock, as formed weak half | 56, 6 | 223, 40 | 9,647,286, 1,155,860 |
| L3: settled reading −3 thirds on a formed weak half, a prepared code stock, a double | 3, 14, 9 | 20, 54, 28 | 577,951, 1,931,082, 1,350,003 |

## Controls

| Control | What it has to do | Outcome |
| --- | --- | --- |
| K1, write withheld | Return all 49 inputs and form no single | Pass: 49 returned, 0 changed |
| K2, guard removed | Give a table that differs from the registered one and change an input that holds a load-one stock | Pass: 22 changed, 20 of them with a load-one stock at repeat probability 1/2 |
| K3, full exchange | Return only the 7 inputs of equal labels | Pass: 7 returned |
| K4, planted receipts on the Level 1 arrays | (a) a quiet seam at a single rewritten as strict is reported under P3, (b) a strict seam rewritten as quiet under P1 or P2, (c) a peer load changed at one end under P4 | Pass: (a) P1 and P3 fail, (b) P2 fails, (c) P4 fails; the unchanged arrays pass all four |
| K5, earlier readers | Strict core seams equal the 577,724 enclosed births and the 288,965 of [`full-r3000.json`](../electric_localization/full-r3000.json); the Level 1 and Level 2 services and settled loads equal those of the [free-body census](../../premises/free_body/README.md) | Pass on all four comparisons |

The earlier receipt was replayed with its own reader in verify mode and reproduces. The count of later services at the charged formed halves, 546,053, equals that receipt's too; this comparison was added after the pre-registration and is no criterion. The tests add five planted violations on a four-owner toy, each reported under its criterion.

## What observers record, clause 1

**Which state.** A load-one stock in one of the two weak levels at one owner's address. Its owner and the partner read, from the signed flux of their seam and the declared charge table `(0, 1, 1, 1, 0, −3, −3)`, which end holds the reading −e and which the reading 0. The charge was on the double before the service, and the service leaves it at the former double or moves it across the seam, 288,965 of 577,724 times to the former vacancy.

**By which registered process.** The strict branch of the native charged write, step 2 of the specification: "On a blank work seam the coarse guard asks whether the absolute contrast is two. The strict branch of the native charged write sends a double and a vacancy to two weak load-one stocks". Nobody places the births. They occur where the registered preparation puts a double beside a vacancy on a seam that both owners enroll.

**Against which alternatives.** The service changes 2 of 49 inputs and returns 47. A double beside a vacancy on a served seam is the state that the dynamics does not keep: 577,724 of 577,724 such contacts in the core are strict, none is quiet, and no served seam settles at the loads {2, 0}. With the write withheld no single forms. With the guard removed or under the full exchange a load-one stock leaves its owner.

**Localized.** After its formation each formed half reads load one at every later service of its owner, the service is quiet and both ends read zero current: 546,053 later services at the charged halves. The reading is an address in the record network. No range in the units of an observer's ruler is read, and a formed half has at most two later services in the run.

**The limits.** The selection acts on a contact and on no carrier of the charge. The service keeps 1,350,003 of the 1,927,937 prepared doubles of the core as doubles, each with the same reading −3 thirds, and it leaves 62,374 doubles beside a vacancy on seams that are not served. Of the settled readings −e in the core 577,951 sit on formed weak halves, 1,931,082 on prepared code stocks, whose sharp reading is one sample of a five-level code, and 1,350,003 on doubles. The service treats the charged half, the neutral half, a colour single and a double away from a vacancy alike: it returns them.

**Kind of evidence.** The guard and the quiet branch are text of the specification, and `electric.repair_terms` writes them as one condition. The law table reads that condition back. The archive is written by the kernel that applies it, and its producer stores zero current on every quiet seam, so P1 to P4 check the custody of the archived process against the law on every seam and are no second reading. The same holds for the neutral partner in [row 19](../../row_19/NEUTRAL_PARTNER.md). What the census adds to the proof is the complete table of service loads against service kind, the reciprocity of all 20,250,000 receipt pairs, and the populations L1 to L3, which no theorem fixes.

## Clause 2: no energy of the selected state is read on the registered law

- **Native records are the same for every energy per unit of load.** `history_phase_invisible` and `work_difference_invariant` in [`NativeMassIdentifiability.lean`](../native_mass_identifiability/NativeMassIdentifiability.lean) take as premise that the writes conserve total load. The table reader of this census stops on an outcome that changes the total load, and it meets none in the registered service or in the three controls. The [receipt](../native_mass_identifiability/result.json) of 904,320 held-reference probabilities and 339,120 weak-sign correlations, equal within 10⁻¹² under a common phase on the load-one levels, was replayed in verify mode and reproduces.
- **The selected single has no translation branch on the law.** No native instance moves a settled single on the complete spheres, 0 of 186 and 0 of 789 ([free-body census](../../premises/free_body/README.md)), and where a load difference ends at another owner the reunion detector accepts that owner's stock with probability at most 1/25 ([one body or a relay](../../experiments/one_body_or_relay/README.md)). A recoil on a mass shell has no object.
- **Every energy number on file is commissioned or supplied.** The chamber, guide, thermal and battery weighings read the declared exchange generator, and their values depend on the support ([weighings](../../../particles/WEIGHING.md), [free-body census](../../premises/free_body/README.md), [resonance on one cell](../../experiments/cell_resonance/README.md)). The 511 keV assay weighs a compact mode that an inward exchange and a projector prepare. Every indexed strict birth has zero overlap with that mode ([compact selection](../compact_selection/README.md)). The weighed object is another object than the selected one.
- **The declared field assigns the single no energy of its own.** The static field energy of one charge depends on where its compensating charge sits ([solution sheet, premise "Field energy of one charge"](../../solutions/row_02.md)).

These records fail the test that sent rows 14 and 22 to Open: the weighed number does not depend on the selected state. They carry nothing for the row.

## Clause 3: the second quantity

One comparison is on file: two separately prepared compact modes read 1,021.62 keV against a predicted 1,022 keV with the exact single, 99 percent interval 997.62 to 1,045.62, and 1,022.62 keV with the measured single ([receipt](../defect_comparison/electron_decision/ow02.json)). `two_copy_anchor_preserves_additivity` proves that the ratio holds for every energy per unit of load, so the comparison cannot fail on the quantity it would validate. It is read on the commissioned mode. No second quantity of the selected state is on record.

## Does the first clause carry a Partial?

The [register](../../../../../../docs/registers/README.md#statuses) reads: Partial, "part of the observable is shown: some clauses, a restricted domain or preparation"; Open, "no result in the current material".

**For Partial.**

1. The row's requirement in the [criterion register](../../../../../evaluation/openwave_criteria.json) is three demanded acts in two sentences: "Select a localized state dynamically. With its energy anchored at 511 keV, predict and independently measure another physical quantity fixed by that anchor." The first sentence stands alone. The audit answers that the double beside a vacancy is no state of the single, and that the changed laws replace the guard under test.
2. The benchmark names a process-selected state in this row. The audit reads that as the common precondition of every static row and no part of this one. Its `regime` text earns a static row "from a state the model's own process selects and the structure of that state". Its M10 cell for this row names two things that would move it: "a process-selected state, and a second anchor-fixed number that agrees with measurement". Its M4 cell holds ⚠️ on "Wave-center standing-wave lock-in demonstrated; mass values come from EWT's analytic equations", with no mass from the dynamics of the simulation.
3. Row 19 is the nearest precedent. Its Partial rests on one statement under its first clause: the neutral partner of a strict birth keeps load one and the table entry zero at its birth address, by a finite proof and the native columns, and "The rest energy is open" ([neutral partner](../../row_19/NEUTRAL_PARTNER.md)). The statement here is the charged partner of the same births, by the same rule, with the same quantity open, and it adds the formation and the unselected state.
4. The measured part depends on the properties that the clause names. A double beside a vacancy is not kept. A law without the guard moves the single. In rows 14 and 22 the measured thing was offered as the named property and did not depend on it: a supplied placement, a work equal for every colour. Here nothing is supplied and nothing is offered as an energy.
5. The rows that the audit holds Open on the same births, 09 and 24, each demand one act that the records do not carry out: identifying a light neutral product, identifying a decaying heavier parent. Row 02 demands separable acts, and the first is carried out.

**For Open.**

1. The row is named "Electron rest energy (mass)" and is validated only "when a second quantity fixed by that anchor agrees with measurement". The first clause names the object to be weighed. Clause 2 shows that no native record reads its energy, and that every native record is the same for every value of that energy. Read at the level of the row's name, the measured part does not depend on the property the row names, which is the test of rows 14 and 22.
2. The persistence of the single is the observable of row 04, graded there, and the neutral twin carries row 19. A third grade on the same receipts adds no reading of this row's quantity.
3. The selection is a guard written in the specification. The audit's lines on rows 09 and 24 hold that what "follows from the write rule and the table" carries none, and the formation of the charged half follows from the write rule and the table.
4. In the benchmark's sense the dynamics returns the electron among competing states. Here the service converts one kind of contact and keeps every other carrier: 1,350,003 doubles with the same charge reading stay, and most load-one readings −e are prepared stocks.
5. The audit of 10 December had "Selection holds on the process" before it and graded Open.

**Verdict of the audit.** Open. The threshold, applied alike to rows 02, 08, 12, 14, 19 and 22: a Partial needs a record of the thing that the title of the row names, or of a predicate that the test attaches to that thing, which would differ if that thing differed. A record of its bearer that is the same for every value of the titled thing carries none. The titled thing of this row is the rest energy. The selection is the guard and the quiet branch of the specification read back, and every native record is identical for every energy per load. Under the same threshold rows 12 and 08 hold Partial, rows 14 and 22 hold Open, and row 19 holds Partial as the weakest case: its titled thing is a candidate state and "stable" is a predicate of it.

## Expected OpenWave mark

🚧. The reading of the first clause is the guard and the quiet branch as the specification writes them: which inputs repeat is readable before any run, and the process returns that in every state of the single. Under the maintainers' answer "a reading written into the law is a declared source all the same". No energy of the selected state comes out of the process, and no second number exists. The cell text can state the selection and the two missing parts. The bar gives ⚠️ with part of a row open, so an energy of the selected state read on the process would be such a part.

## What the result decides, and what it does not address

It decides that the first clause is a record of the registered primary service on the Level 202 core and on two complete spheres, with a state that is not selected, and that the selection has the limits L1 to L3. It decides nothing on the energy clauses.

Outside this record: the unread birth, which is a weak singlet of two owners with the flux of their seam, so that the charged single exists on the sharp flux read; the booked operations, under which a full exchange moves the single and a port exposure turns its weak level; any lifetime on a calibrated clock; any range or size; the held-reference state of the single, which [row 04](../../row_04/full_local_state/README.md) treats. The Lean modules were read and not rebuilt.

## The energy clauses: is there a bounded computation on the registered law?

None was found, and none was run. Three results on file close the routes inside the registered law: the identifiability theorem above, the absence of a native translation, and the placement dependence of the field energy of one charge. The specification registers a free evolution of the field and none of matter, so under the registered service the records of the single are a constant sequence and hold no frequency and no work.

The smallest step is a decision followed by minutes of computation: a sentence of the specification that registers one free evolution of matter, the decision that rows 04 and 30 wait on in the [audit's table of smallest steps](../../AUDIT_20261210.md#the-smallest-step-per-row). Then the energy of the selected single is read at three momenta on one owner's clock on the complete Level 1 sphere, `shell_selects_offset` in [`FreeBodyCensus.lean`](../../premises/free_body/FreeBodyCensus.lean) fixes the rest energy on one shell, the anchor is applied at the first momentum and the third reading is held out. Run on a commissioned generator, the same computation is a result on a supplied apparatus, and the records of that kind on file read a band that is the same for all five codes of the single.

## Replay

From the repository root, with the external archive mounted ([run guide](../../../RUNS.md#local-data-and-collider)). The census takes about twenty seconds, the earlier census about one minute.

```sh
py=~/.pyenv/versions/3.13.7/bin/python
row=model/candidate_laws/reciprocal_seam/openwave/row_02
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'

# this census: recompute, compare with receipt.json, write nothing
OPENBLAS_NUM_THREADS=1 nice $py -B $row/selected_state/selection_census.py --verify

# tests, with the planted violations
OPENBLAS_NUM_THREADS=1 nice $py -B -m pytest -q -p no:cacheprovider $row/selected_state/test_selection_census.py

# the earlier census of the 577,724 births, its own reader in verify mode
OPENBLAS_NUM_THREADS=1 nice $py -B $row/electric_localization/measure.py "$archive/level202-r3000/material" \
  --manifest "$archive/level202-r3000/manifest.json" --verify $row/electric_localization/full-r3000.json

# the identifiability receipt of clause 2
OPENBLAS_NUM_THREADS=1 nice $py -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.native_mass_identifiability.measure --verify
```

Another archive path is given with `--archive`. Without the archive the tests of the law table, the toy and the receipt run, and the two recomputations on the archive are skipped.
