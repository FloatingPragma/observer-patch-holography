# Which booked triples admit the stationary comparison?

**164,592 distinct issuers have a strict partner and a vacant third receiver inside the reporting core.** Each admits the [two prescribed follow-ups](README.md) without changing the launch labels or reversing the recorded contact order. The scan checks 493,776 distinct holders. These local comparisons require no arrival at observer 0. The archive records no stationary beat at these addresses.

[Counts and examples](eligible.json) · [Issuer scan](eligible.py) · [Seed replay](eligible_native.py) · [Independent totals](eligible_native.json) · [Receiver check](eligible_test.py)

## Count once per issuer

Use Level 202 at radius 13,952, seed 2026120202, sharp shot zero, release 20261203-electric-seams-v1, [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. A is a reporting strict half issuing an admitted booking. Its partner is H and its booked neighbour B. There are 3,567,887 such issuers before screening.

| Exclusive disposition | Issuers |
|---|---:|
| B outside the reporting core | 244 |
| B in core and identical to H | 1,962,373 |
| Distinct B in core with H outside | 59 |
| All three in core, B vacant | 164,592 |
| All three in core, B single | 1,275,786 |
| All three in core, B double | 164,833 |

The last three rows sum to 1,605,211. The [independent scan of opposite home loads](../slice202/census.py) checked the original partner's axis and signed material copy at every such booking, in addition to the receiver copy. Its [receipt](../slice202/census_13952.json) names the same inputs. The compact projection omits the held partner's two bytes. This scan checks A's axis and outcome bytes, B's incoming copy, reciprocal slots, strict and quiet service bytes, charge changes, outward and return signs and all three certificates. It uses the original scan for the held copy. No face closure, witness selection or journal cutoff restricts eligibility further.

## Why there are six classes

A starts with load 0 or 2. The enrolled A–H strict comparison changes it to 1. A–B is quiet and B stays vacant. The low bits of the A–B receipt give A's pre-comparison load. With B vacant the entire byte is 1 if A–H came first and 0 if A–B came first. If A were initially double and A–B came first, its double and B's vacancy would force a strict write on A–B. Both apparent missing classes are therefore impossible.

There is a second order test. The [native service](../../../reciprocal_seam/coupled/coupled_run.cpp) visits edges by descending lexicographic order of their two ballots, larger ballot first within a pair. In two pairs sharing A this orders the neighbours by their ballots alone. Thus A–H first is equivalent to ballot(H) > ballot(B). Each ballot mixes the offset plus seed through invertible shifts and odd multiplications modulo 2⁶⁴. Different offsets cannot tie. Each enrolled visit advances A's depth past its previous value, ruling out equal recorded ranks. The projection keeps only the strict rank. The two order tests agree at **123,178 strict-first and 41,414 gate-first** issuers. The original numeric ranks at [all 39 source examples](../slice202/long_13952.json) also agree.

| A home | A settled charge in thirds | A–B byte | Panel pair | Count |
|---:|---:|---:|---|---:|
| 0 | −3 | 0 | 00, 01 | 20,758 |
| 0 | 0 | 0 | 02, 03 | 20,656 |
| 0 | 0 | 1 | 04, 05 | 30,909 |
| 2 | −3 | 1 | 06, 07 | 30,639 |
| 2 | 0 | 1 | 08, 09 | 30,692 |
| 0 | −3 | 1 | 10, 11 | 30,938 |

[Seed replay](eligible_native.json) recomputes both ballots, three initial loads, four enrolment decisions, the trial, axes, active material bits and [sharp electric outcome](../../../reciprocal_seam/coupled/electric_run.cpp) for every selected triple. A separate traversal of the Collider contact directory starts from formed-to-third pages grouped by issuer charge change, checks B's home and copy and H's home, then reproduces the six sorted issuer hashes. It shares the native inputs.

## What the assignment predicts

Copy the sharp labels to a prepared isolated guide A–H, A–B. Orient both links outward from A. Use zero incoming reference on A–H before the strict service. At release that link has its measured strict change. On A–B the measured primary change is zero. **The absolute incoming field is a setting.** Test f = 0 for the first panel and f = −1 for the second, balancing and holding the exterior separately. Neither value is inferred from a quiet write. Other incoming fields require their own prediction.

With the lower at A the A–H reading h is −3 if A started vacant and zero otherwise. A lower on a leaf adds three on its link. The resulting two columns of fields, the initial word and the order of the two swaps specify every [v4 visit](../../SPEC.md#the-local-comparison) up to renaming the holders and a common exterior phase. Induction over visits gives the panel's charge and occupancy probabilities at every specified matched count. Absolute ranks supply no duration. In particular the stationary gap comparison is conditional on this preparation, isolation and continuing clock. The original bookings and the simulated releases are separate measurements. The assignment supplies no absolute rest energy or species identity.

## Replay

Project the authenticated material with the Collider's `science/reciprocal_seam_v4/compact.py SOURCE WORK`. The input is the run directory containing `manifest.json` and `material/`. To repeat the directory check also run its `directory.py WORK`. From the research root use an output path outside the repository.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.eligible" "$WORK" --export "$WORK/eligible.bin"
.venv/bin/python -B -W error -m "$m.eligible_native" "$WORK" "$WORK/eligible.bin"
.venv/bin/python -B -W error -m "$m.eligible_test" "$WORK"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.eligible_test"
~~~

The optional index has six consecutive arrays of little-endian unsigned 32-bit integers. Each array lists increasing dense issuer row numbers for one panel pair. The [receipt](eligible.json) specifies byte offsets, lengths in records, checksums and one addressed example per pair. These rows are local to the named cut. Across cuts compare native offsets, slots and observations.
