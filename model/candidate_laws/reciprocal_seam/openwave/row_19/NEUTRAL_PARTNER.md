# Does the neutral partner of a strict birth persist?

**Under the law's primary repair the sharp reading of the stock that a strict birth leaves at its weak-upper end, load one and charge zero in the declared charge table, is unchanged at its birth address.** The law's own strict repair turns a double beside a vacancy into the two weak single stocks. In the sharp electric read one end carries the table entry −e and the other the entry zero. The rule that fixed the charged single in [row 4](../row_04/QUIET_SELECTOR.md) applies to every load-one stock, so it fixes the neutral partner too. A finite proof gives this for every sequence of admissible receipts, and every native column of the released kernel that holds the neutral single is the identity. Of the official clause, "a stable massive excitation with measured neutrality", this record proves that the sharp reading of a stock formed by the law survives primary repair. The zero is the declared table entry and no measurement of an absolute charge. The rest energy is open. [Finite proof](NeutralSingle.lean) · [Replay](neutral_partner.py) · [Machine receipt](neutral-partner.json)

## The object and its two readings

A strict birth is the one enabled primary repair of the law: loads `(0, 2)` or `(2, 0)` at the two ends of a seam become `(1, 1)`. The two products are the two weak levels of the stock alphabet. The specification declares the electric readings of the seven labels in thirds of e, with 0 for the upper weak level and −3 for the lower. After the birth one end reads `(load, charge) = (1, −3)` and the other `(1, 0)`. Which end carries the neutral entry is the branch of the birth, with weight 1/2 each, and one coin per seam in the archive. Neither prepared end of a strict birth is a single. Elsewhere the sealed preparation writes singles with the same reading, one prepared single in five. [Electric seams](../../SPEC.md#electric-seams) · [Neutral daughter on the complete Level 2 sphere](../row_09/FLUX_DAUGHTER.md)

The release stores, for each owner, the flux changes of its three gateways from the prepared seam values and two table-valued charge bytes, the prepared and the settled charge. The two ends of a birth carry the two weak table entries, and the seam records their difference of three thirds as its current. That is consistency of the bookkeeping. No reading of this record fixes the absolute zero: the same kernel conserves a table with the two weak entries exchanged and a table shifted by a constant per unit of load. [Electric calibration](../row_01/regional_moments.py)

## Why no primary repair changes it

For loads `a, b, a′, b′` in `{0, 1, 2}` with `a′ + b′ = a + b`, the inequality `a′² + b′² < a² + b²` holds only on `(0, 2) → (1, 1)` and `(2, 0) → (1, 1)`. A contact that holds a load-one stock at either end has no descending branch. The proof takes as its hypothesis that a completed repair with no enabled descent is the identity on the load and charge readings of both ends. By induction over an owner's receipts a load-one reading then stays at its owner through any number of admissible receipts, whatever its charge. `neutral_at_each_receipt` states this for the neutral partner and `partners_at_each_receipt` for both partners of one birth. The statements use the load and the charge alone and no energy, and they single out no charge value. [`NeutralSingle.lean`](NeutralSingle.lean) · [Label-level statement of row 9](../row_09/NeutralRelease.lean)

The replay checks that hypothesis on the released kernel. All 39 native columns that hold the neutral single (thirteen ordered pairs of labels, three incoming flux words) return the same two labels and the same flux with amplitude one. This is the check that can fail: a column that changed a pair with the neutral single would stop the replay. The Lean statement carries no flux word, so the constancy of the flux rests on this check.

## The exchange alternative

A full exchange is the alternative that keeps the two loads as an unordered pair, the total charge and the squared-load score. At a neutral home it changes a reading that the home owner holds for six of the seven peer labels: beside a vacancy the home reads load zero, beside a colour single charge +1/3, beside a charged single charge −1, beside a double load two. Only an exchange with another neutral single leaves the home reading as it was. `exchange_with_vacancy_is_no_repair` and its three companions state that none of these is an admissible primary repair, which holds by the definition of the admissible step. On four named contacts of the camera a fresh exact instrument closes an electric cut around each end, with the declared table as its reference: the native service keeps `(1, 0)` at the home, and the inserted exchange puts the peer's reading there.

## Level 202 run and camera

Release `20261203-electric-seams-v1`, run `level202-r3000` of 14,382,469 owners, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive is written by the same kernel. Its producer writes the settled charge as the prepared table value plus the birth flux and stores a zero current for every quiet seam, so an archive of these producers cannot hold a later contact that moved the load or carried a current. The counts below check the custody of the archive against the kernel on every strict birth of the run. They are no second reading and add no weight to the proof. The neutral partner of a birth is named from the settled pointers and checked against the birth record.

| Reading in the whole run | Count |
| --- | ---: |
| Strict births | 615,378 |
| Neutral partners whose settled pointers read load one and charge zero, with the charged partner at −e | 615,378 |
| Neutral partner at the endpoint that was vacant before the birth | 307,576 |
| Births with one and with two later contacts of the neutral partner | 228,004 and 176,624 |
| Later contacts of a neutral partner, each a quiet service with zero current at both ends | 581,252 |
| Later contacts in which an exchange would change the neutral home's reading | 489,890 |
| Neutral singles that the sealed preparation placed, each settled at load one and charge zero | 2,055,963 |
| Completed contacts of those placed singles, each a quiet service with zero current | 5,418,606 |

The peers of the 581,252 later contacts read vacancy in 74,935, a colour single in 249,075, a charged single in 90,992, a double in 74,888 and another neutral single in 91,362.

These are the readings of the settled primary cut. The booked terminal comparison of the same run exchanges 134,021 of the 615,378 neutral partners with a sibling stock and returns them. On the outward leg 127,783 of those homes hold another reading, and the return restores the seam value in every case. For 86,248 of them the receiver applies a signed port exposure to the delivered stock, and the electric archive records no label after it.

The camera `row9`, centred on owner 1569394661, holds 10,210 of those owners. It was published with the Collider on 3 December 2026 for the row 9 lesson, and it carries the four named contacts of the exchange alternative.

| Reading on the camera | Count |
| --- | ---: |
| Complete strict births | 414 |
| Neutral partners whose settled pointers read load one and charge zero, with the charged partner at −e | 414 |
| Neutral partner at the endpoint that was vacant before the birth | 209 |
| Births with one or two later contacts of the neutral partner | 267 |
| Later contacts of a neutral partner, each a quiet service with zero current | 380 |
| Later contacts in which an exchange would change the neutral home's reading | 319 |
| Neutral singles that the sealed preparation placed, each settled at load one and charge zero | 1,506 |
| Completed contacts of those placed singles, each a quiet service with zero current | 3,957 |

The peers of the 380 later contacts read vacancy in 57, a colour single in 136, a charged single in 68, a double in 58 and another neutral single in 61. Twelve strict seams are left out of the camera count because a neighbour of an endpoint lies outside the camera, and the whole-run count holds them. On the complete Level 2 sphere of 320 observers the same comparison gives 20 strict births and 19 later comparisons at the neutral endpoint with no change of charge. [Level 2 counts](../row_09/FLUX_DAUGHTER.md)

## Scope

The result holds for the sharp load and charge readings in the native primary material service: strict and quiet repairs. A home has at most two later receipts in the run, and the receipts order the services of one owner with no reading of a clock. The object exists on the sharp read. On a coherent copy the two ends of a birth share one weak singlet with the flux of their seam, and the record says nothing about that copy.

Outside the primary pass the reading changes. A booked full exchange delivers the neutral stock to another owner, which is transport by a booked operation and no decay. A booked port exposure turns the weak label at fixed load: one signed pulse of π/6 takes the upper weak level to the lower with probability `sin²(π/12)(1 − n_z²)`, between 0.0185 and 0.0670 over the twelve ports. The record gives no lifetime on a calibrated clock, no coherent particle and no species.

**The rest energy is open.** Every native write, exchange and port turn conserves the total load, so an energy offset per unit of load leaves every transfer of this menu the same and moves the energy of a single against the vacancy. The same records admit a neutral single of zero energy and one of positive energy. A reservoir calibrated against the vacancy, or a dispersion with a nonzero intercept at rest, would decide it. [Energy offsets on this channel](../row_09/NeutralRelease.lean) · [Identifiability of the native energy](../row_02/native_mass_identifiability/README.md)

As a dark-matter candidate the neutral single also owes a neutrality reading whose zero is no table entry, an abundance, a distribution and a gravity reading, and none is on record. The particle-free account of excess gravity is a separate question and earns nothing from this record. [Row 19](../solutions/row_19.md)

## Reproduce

From the RER root, against the published camera and the mounted run:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_19.neutral_partner \
  ../large-defect-collider \
  '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r3000' \
  --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_19/NeutralSingle.lean)
```

The replay [`neutral_partner.py`](neutral_partner.py) reads the kernel, the Row 9 camera and the full native arrays, and the [independent review](submission_preparation/REVIEW.md) rebuilt the counts with its own reader. The [row 19 packet](submission_preparation/archived_packet/README.md) documents the particle-free route, which is tracked apart from this clause.
