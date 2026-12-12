# What reaches another pair if every load stays the same?

A sender can put the negative charge at one end of its pair or the other.
Either way, both ends carry one stock. On a second pair, the frequency
of a successful return changes with the sender's choice. **The receiver
can tell the two choices apart. On its own it cannot tell whether the
sender kept their relative phase.**

If the sender keeps a coherent pointer and reports one bit at the end,
the two observers can check that phase together. On contacts 10–11 and
25–66 the calculated agreement with a maximally entangled reference
is **0.59695** after 207 local records. Any device that reads the
encoded input and prepares a replacement from its classical answer
scores at most **0.5**. Hiding the final bit gives **0.38216** in this
direction, exactly the result of losing the phase at launch. The charge
stays on its original side until the terminal measurement. The result
concerns information recoverable with help from the sender.

[Design](DESIGN.md) · [Finite implication](PROOF.md) · [Lean identities](Pointer.lean) · [Comparisons](comparison.json) · [Pointer probabilities](readings.json) · [Independent check](AUDIT.md)

## What was measured

Use the three [strict contacts](../../row_23/pair_response/README.md) on
the complete 80-owner Level 1 sphere. The source A compares its starting
choice on separate copies. The third contact T participates in the same free
evolution. B measures which end carries the charge on one set of copies.
On others it sets one of two phases, returns the pair and reads the blank
flag. Everyone counts their own continuing records from release. Their
clocks agree by c3 and c6. With each choice of T kept private, take both
possible locations of T together. The other experiment uses T's reported
location to choose the interpretation of the returned signs. It counts
both locations, each with weight one half.

A sharp label is a separate experiment from the coherent pointer. In the
latter A copies the location **coherently** into a private two-level
pointer and reads nothing at launch. There is no material service or
control pulse during the wait. At its end A recombines the alternatives
with its private coins and reports whether the pair returned to blank.
Both outcomes count. The pointer and B compare signs on fresh copies.
The [proof](PROOF.md) shows why one classical bit from A suffices and
why withholding it loses the comparison. The extra coherent memory,
phase settings and terminal operations belong to the apparatus.

## Results on the three pairs

Two correlations give a lower bound on the Bell overlap. For each pair
try all waits from 0 to 1,024 on the same construction. At the peak of
this bound measure a third correlation to obtain the overlap itself. The
two directions give the same overlap. Hops count the shortest chain of
enrolled contacts between either endpoint of each pair.

| Contacts | Hops | First bound above ½ | Peak wait | Bound | Overlap | Dephased, either direction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1–3 and 10–11 | 4 | 170 | 1,013 | .70750 | .77550 | .44073 / .41302 |
| 1–3 and 25–66 | 1 | 576 | 766 | .85517 | .87616 | .44698 / .48061 |
| 10–11 and 25–66 | 6 | none | 207 | .46193 | .59695 | .38216 / .34880 |

T is unread in this table. Even the best continuous phase settings in
the two-correlation test give a bound of only .49599 or less for the last
pair. The third comparison decides that case. A bound below ½ alone
does not imply loss of entanglement. At zero delay the chosen overlap
is .25. At 11 records all three readings fall below .411. At 1,024 they
are .65676, .47114 and .35853. They do not certify persistence throughout
the wait. The test requires a continuing clock past the archived tips
of 11 for all six endpoints.

Using T's report on all pairs is an exploratory extension of the
failure control in the [design](DESIGN.md). At count 380, A at 1 and B
at 10 give a bound of .95406 and an overlap of .95444. For a sharp message
B can guess A's chosen end with probabilities .98248 and .95987 in
the two T groups, or .97117 overall. Dephasing at A leaves this guessing
test unchanged while reducing the Bell overlap to .48559. The announced
calibration costs one further classical bit. No outcomes are discarded.

## Which Collider comparisons carry over?

The [catalogue reader](https://github.com/muellerberndt/large-defect-collider/blob/16c35a3dd25ef22c7edd4cc7291357670f6e371c/docs/LSS/reading-index.js)
gives several ways of telling what a receiver saw. Their Level 202
records have distinct preparations and detectors.

| Observer records | Connection to this test |
| --- | --- |
| [Primary](https://ldc.floatingpragma.ai/catalogue.html#primary) and [load](https://ldc.floatingpragma.ai/catalogue.html#load) | Use both endpoints and their signed electric changes. A zero can be one branch of a strict repair. The two unit loads by themselves hide the branch. |
| [Motion](https://ldc.floatingpragma.ai/catalogue.html#motion) | A one-unit intervention leaves a trail of changed loads. Here changing the charged end leaves no such load difference. A primary [relay of loads](../released_carrier/README.md) would miss both choices. |
| [Booked](https://ldc.floatingpragma.ai/catalogue.html#booked) | The archived sharp outward swap and inverse can return the original value. Here a terminal coherent analyzer recombines each interrogated pair. No swap carries the source stock across the gap. |
| [Flight](https://ldc.floatingpragma.ai/catalogue.html#flight) | Signed pulse and matched zero trials calibrate a field response. Here the additional comparison pairs the receiving phase with a retained pointer. This is neither a photon count nor an identification of the catalogue's propagating excitation. |

The calculation uses the [declared construction](../../../SPEC.md#declared-construction),
the [charged return](../../row_23/released_onset/PROOF.md) and the
[optical calibration](../visibility_calibration/README.md). It adds a
terminal pointer test to the [two-birth question](../two_pair_witness/README.md).
Selecting a wait to exhibit information transfer gives no free particle
trajectory, rest energy or binding. The [radiative persistence test](../../row_04/quantum_flight/README.md)
uses a different emitter and a number-resolving instrument. No row grade
follows from this comparison.

## Reproduce

The mounted Level 1 manifest SHA-256 for release `20261203-electric-seams-v1`,
seed 2026120113, is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The catalogue SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
The [receipt](comparison.json) also binds the archive, strict service
and Collider sources. The 70 detector banks are calculated model
probabilities on replicas, outside the archived observation journals.

From RER with NumPy, SciPy, pytest, Node and the sibling Collider
checkout, run the following. Add `--archive-only` to the first command
to omit the mounted-drive comparison. The tests use committed files
alone.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.experiments.same_load_signal
d=model/candidate_laws/reciprocal_seam/openwave/experiments/same_load_signal
python3 -B -m "$m.pointer"
python3 -B -m pytest --import-mode=importlib -o consider_namespace_packages=true "$d"
cd Lean
lake env lean -DwarningAsError=true ../"$d"/Pointer.lean
```
