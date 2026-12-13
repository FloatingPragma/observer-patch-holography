# What would a naturally vacant receiver see after release?

**A receiver can distinguish the registered v4 release from recording every intervening position.** At its fourth continuing record the probability of receiving either weak stock rises by more than .242 against that control. Counting only the negative stock can miss the difference completely.

[Archive reader](follow.py) · [Observer 0 comparison](follow_arrival.py) · [Interval calculation](follow_test.py) · [Catalogue cases](follow.json) · [Native row search](follow_prefix.json) · [Journal matches](follow_arrival.json)

## Three holders with two reciprocal receipts

In Level 202 shot 0 keep a strict double and vacancy opening at A–H where A also has a quiet contact A–B and a booked exchange into B. Require B vacant before and after the primary repair. All three holders must be certified core reporters. Compare enrollment, slots, priorities, contact decisions, both endpoints' local load reports and the opposite signed charge changes. Check the booked exchange and its inverse at A and B. The booking uses a matched idle cohort. Both contacts are oriented out of A. The two priority values determine visit order on a released copy.

One example is [footprint 79044327023612](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044327023612), quiet witness 4435141-4435150/3. The offsets A, H, B are 1442341204, 1442341236, 1442341207. A and H recorded loads 0 and 2, then one each, with outward increments −3 and +3 in thirds. A and B recorded a quiet comparison, then +3 and −3 on the separate exchange and zero on return. At observer 0 the three **initial** loads arrived through slot 0 at journal versions 6785, 6784 and 6786 respectively. These arrivals date receipt of the home records. The later charge changes belong to the local instruments.

The radius 7,904 replay matches all [eleven distinct cases](../../../reciprocal_seam/openwave/row_02/catalogue_balance/CROSSCHECK.md) selected from the quiet-witness catalogue. Four booked receivers read −3 and seven read zero. Observer 0 received all 33 home reports. By contrast its certified prefix contains none of the home reports from a separate search taking the first twelve eligible A rows among the first 65,536. Missing reports remain null. A third search starts from the journal and gives eight further disjoint triples with all three home reports, including 1360007505, 1360007516 and 1360007507 at versions 7483, 7482 and 7484 through slot 2.

## The v4 comparison

The archive supplies a sharp opening, the two existing contacts and their priorities. On separate copies prepare the measured weak signs and the vacancy. Freeze the exterior. Use zero for both pre-repair link references and add the recorded strict write at A. Repeat with the A–B reference set to −1. Only changes were archived. These two absolute settings, the exterior that balances them, the isolation of the tree and the release are supplied. No extra settlement or continuation of a sealed journal is assumed.

Use the [registered contacts](../../SPEC.md#the-local-comparison) in ascending local priority, alternating after release. Align the three continuing-record counts including waits. On fresh copies at counts two and four compare B's occupancy, B's negative sign and the odd probability of the full A–B exchange including its electric write. The copied control leaves a distinguishable record of the complete word after each visit and sums over those records. Its odd probability is exactly one half because no word of the three distinct labels is fixed by A–B.

For the example above the gate goes first at priority 33, followed by the forming link at 34. The following are unconditional calculated probabilities at the zero setting.

| Count | B occupied | Copied | B negative | Copied | Odd on A–B |
|---:|---:|---:|---:|---:|---:|
| 2 | .499698 | .499698 | .499698 | .499698 | .468822 |
| 4 | .871047 | .624924 | .621198 | .375075 | .618422 |

The [independent test](follow_test.py) covers both initial charges at A, both settled signs, both priority orders and both references. For each of these sixteen settings enumerate all six words. Determine each outward link by subtracting the charge change of its leaf. For every exchanged pair compute the two-amplitude rotation with half price difference d, exchange rate g = π/4 and frequency √(g²+d²). Keep the mean phase including the inactive link. In the copied control transfer probability between the two alternatives is g² sin²(frequency)/frequency².

At two counts each of the four paths has a distinct terminal word, so copying preserves the two position probabilities. At four counts the interval calculation gives an occupancy increase above .242 and an absolute odd contrast above .0097 in every setting. Errors below .12 in each occupancy probability or .0048 in each odd probability suffice to distinguish the respective comparisons on the stated preparations. With A initially released neutral and A–B first, only the path holding the initial neutral at A, exchanging A–H and then transferring the negative stock can put the lower at B by count four. The last A–H visit cannot affect B. This explains the lower-only blind spot.

## How to check a larger slice

Start from a run directory with the same material layout, shot, centre, native address base and seed. Check the run manifest and [census](census.md). The first reader scans a bounded origin window and both ends of the chosen comparisons. Its per-case digest concatenates the A,H,B row bytes in the seven-file order in `FILES`. In catalogue mode the radius 7,904 reader also verifies the selected blocks against the Collider index.

The second reader authenticates the central journal and streams it in blocks of 262,144 origins. It checks the input triples and looks up the eleven historical anchors by native offset, allowing changed row ordinals. For additional examples it takes at most eight disjoint triples per category, requiring all three reports in the same block. The interior search requires versions through 7,904 and offsets inside the earlier bounding interval. The outside search requires **all three versions above 7,904 and all three offsets outside 1359216640 through 1610612735**, the previous sorted key range including its halo. This sufficient exclusion misses possible cases inside that interval. Neither search estimates a prevalence. The final check compares the catalogue's journal versions, suppliers, loads and contact matches to the archived replay and verifies the v4 predictions on the additional examples.

Validation uses release `20261203-electric-seams-v1`, seed `2026120202`, radius 7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From the research repository use Python 3.11 or later. Use a separate output directory to preserve the small reference files.

~~~sh
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
out=$(mktemp -d)
module=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
.venv/bin/python -B -m "$module.follow" --run "$run" --catalogue --output "$out/anchors.json"
.venv/bin/python -B -m "$module.follow" --run "$run" --output "$out/prefix.json"
.venv/bin/python -B -m "$module.follow_arrival" --run "$run" --input "$out/prefix.json" --output "$out/arrival.json"
.venv/bin/python -B -m "$module.follow_test" "$out/arrival.json"
.venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/slice202/follow_test.py
~~~

For another run set `run` to its directory and omit the catalogue command. The local contacts and the central journal belong to the shared primary. Only the separate post-release predictions test v4.
