# Two receiver load reads from a settled Interval Echo archive

In the level-13 strict archive, observer 1,131 retains three vacancies and two
doubles at round 96. Two unwritten gateways connect this source to observers
1,128 and 1,129. The exact native continuation gives positive short-exposure
support for a joint read where each receiver gains one vacancy and one double
and the source retains a vacancy. This calculation uses the source and
surrounding load records as archived. The comparison on the unit-filled host
used two prepared pairs. [Complete records](results.json) ·
[Prepared level-202 comparison](../../wide_ejecta_support/README.md)

## Preparation and receiver records

Read the original archive in ascending owner order. Owner 1,131 is the first
of 1,132 inspected addresses with at least three vacancies, one more vacancy
than doubles, and unwritten gateways to two distinct owners. The reciprocal
records bound a complete 36-port material component. Its 83 unwritten contacts,
nine written interior contacts and five written exterior contacts are retained
in the receipt. The initial chamber has 11 vacancies, 23 units and two doubles.
At each written contact both readers agree on its round, unit loads and opposite
orientations of the signed write.

Leave the vacancy at source port 1 for the terminal read. On each receiver,
consider both orderings of every unwritten internal contact with two original
unit reads. From 432 joint receiver words, select one using the shortest-path
lower bound from the initial readings, with address order breaking ties. This
is an exploratory choice made from the archived loads and contact geometry. The
selected vacancy and double read ports are 0 and 10 on observer 1,128 and 2
and 6 on observer 1,129. The terminal comparison fixes every other load, with
units at the four source departure ports. All existing receiver vacancies
retain their original terminal addresses. The joint observable accepts that
36-port word and groups every other terminal word as a refusal.

## Finite implication

The first-read calculation uses the registered free contact law after the
strict history has settled. The local integer check verifies all nine blank
columns and the 36 written magnitude-two columns. On a blank contact each
unequal-load exchange has generator entry `-1/2`. A magnitude-two written
contact preserves both endpoint loads, including on the exterior cut. Its
memory and diagonal terms cannot contribute at the first order that reaches
the target word. These facts suffice for the leading term without selecting
a joint reversal parity for the written records. [Exact local operator](../../../photon_identity/native_emission/measure.py)

The minimum matching distance for each load value lower-bounds how far those
loads must travel. An exchange moves two loads by one contact each. The
largest of the three distances, or half their sum rounded up if larger,
therefore lower-bounds the remaining exchange count at every explored word.
The exhaustive search finds no terminal word by 14 unlike exchanges and
**4,252,758** shortest sequences of length **15**, with the same count from
the reverse search. Every shortest sequence contributes the same signed
generator product. The leading acceptance probability is therefore
`(4,252,758 / (2**15 * 15!))**2 * t**30`, with coefficient
approximately `9.85e-21` in the native exchange convention. The nonzero
coefficient establishes positive support for sufficiently small nonzero
exposure on the named continuation. This is an exact finite calculation
with no sampled counts. Parking either source gateway preserves the isolated
receiver's load counts, which differ from those required at acceptance, and
forces the joint probability to zero. The parked control uses the native
zero-contrast write, whose nine load columns have zero action.

The strict run supplies the addressed source and contact records for this
implication. The continuation predicts a joint material load reading on
this preparation. Separate product energy and work reads,
and a charged-current comparison on the same event, remain necessary for a
charged-family or neutral-particle identification.

## Replay

From the RER root, use Python with NumPy and SciPy. A minimal local archive
copy contains `manifest.json`, `source.zip`,
`analysis/observer_zero_radar.py` and `records/00000.pack`. The archive
reader verifies the manifest and internal seam table against their registered
hashes. The replay checks the size and SHA-256 of the one record shard. This
command regenerates and compares the full receipt.
[Archive access](../../../../../../../docs/research/LSS202_DATA.md#interval-echo-strict-repair-on-level-13)

```sh
DATA='/Volumes/My Passport/OPH Universes/strict-level13-seed20261126'
PYTHONPATH="$DATA/analysis:." OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 -B -W error \
  -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.settled_pair_search.archive_coarrival.measure "$DATA"
```
