# What the two markers tell the clock

D and B send two distinguishable marks through the eight enrolled
homes. The receivers compare the final labels and test whether a
reverse sequence brings the marks home. On accepted preparations
they recover all three alternatives of the source clock and their
relative phases. A complete uninterrupted list of the seven contacts
gives exactly the same quarter turn as two selected exposures. With
[one moving mark](https://github.com/FloatingPragma/observer-patch-holography/blob/e772fbe7f17d42aeabdbb4a2db0d209e2b146546/model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/raytensor/diamonds/PERIOD.md) the second independent
quarter turn is missing.

H and Y time the same intervals with a charge. **Their phase advances
twice as far during the full list.** Even counting extra revolutions
of the source leaves no single constant rate in the exact comparison.
Changing which contacts run changes the generator. An identification
with proper time needs a separate clock comparison along the same
reconstructed path with the same freely running apparatus.

[Preparation and proof](PROOF.md) · [Clock readings and failures](METERS.md) · [Experimental plan and addresses](PLAN.md)

## Which observations enter

The contacts and their priorities come from Level 202 World fork 204,
release `20261216-recorded-seam-v5`, job `20261216-v5-r13952-02`,
seed 2026120202, shot 0. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [contact extract](../../returns/sites.json) has SHA-256
`1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`.

Each later reading is a fresh simulation on a replica. The initial
stocks, electric fields, common basis for reading the positive
labels, isolated contacts, helper tests and copies are supplied.
D and B start the comparison at successful preparation. Each home
counts its own prescribed contacts to its terminal question.
The endpoints are compared across matched trials. The list count
specifies the stopping rule. H and Y supply the timing measurement.

## What the receivers predict

The [reader](reader.py) uses the initial reverse tests to predict
the joint locations of both marks on separate trials. The 16 tests
give 896 probabilities. They include the two exposures, one full
list, 1,025 full lists and extra terminal contacts. Every predicted
interval meets its measured interval. The largest estimated total
variation distance is 0.000220 or less, with upper bound 0.00488.

* The reverse detector finds at least 99% of each accepted
  preparation in the three alternatives. Sending the sharp stocks
  directly gives 4.904% to 4.918%.
* For the four coherent inputs the joint readings after 1,025
  lists and after the two exposures differ by less than 0.0008
  in total variation. Sending the sharp stocks directly gives
  more than 0.819. Starting the outward fields at −1 in place
  of −2 gives more than 0.34 for each coherent input. This
  control changes both the preparation and the subsequent motion.

The exact inference uses the [preparation proof](PROOF.md).
A lower bound on the detected weight alone would leave room for
interference from outside the three alternatives. The finite
tests check the predicted frequencies on this preparation.

## Replay

From the repository root set `OPH_LDC_ROOT` to a checkout of the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/bdc6d678ede93b2f9f143dc8f764bf515510fa3f)
with Node 22.14 and the OPH Python dependencies available.

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.markers
python -m "$p.release" "$OPH_LDC_ROOT"
python -m "$p.reader"
python -m "$p.meters" "$OPH_LDC_ROOT"
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/raytensor/markers
```

[Collider adapter](collider.mjs) checks the source digests after
normalizing line endings. It exports the existing release functions
in memory. A disjoint matching pays each internal field once.
The adapter removes duplicate spectator phases when composing
single visits. The separate [OPH calculation](release.py)
exponentiates the generator for a whole matching. The two replays
compare probabilities before drawing grouped counts. Passing
`--write` to either experiment replaces its own receipt.
The tests also replay both receipts from OPH alone.
