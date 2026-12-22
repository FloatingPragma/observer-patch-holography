# Can two receivers work out which charge moved?

**On eight matched Loom and Spindle histories they recover every
transfer after write five.** Home 0 and the last home hide the
starting inventory and the individual load words. They read which
hands fired and which opening was larger at every contact for five
writes. Then they use only the firing pattern through settlement.
Five histories have one possible continuation. In each of the
other three, one extra comparison settles the choice between two.
The receivers can check the inferred sign of a long track with
electric readings excluded from this search.
Spindle is the reference law. Loom is its control. The final law has not been found.

[Reader](charge_identity.py) · [Enumeration in a different order](test_charge_identity.py)
· [Why the paths survive](../../archived_laws/unison/CHARGE_IDENTITY.md)
· [Electric instrument](../unison_loom/BALANCE.md)

## 1 · What is shared across the two preparations?

Use all four 80-home and four 320-home runs of each law. Compare
the active deliveries to 0 and 79 or 0 and 319. The two
[Spindle](charged_flight.py) and [Loom](../unison_loom/charge_choice.py)
readers check the files and both receipts. The SHA-256 digests of
the deposited manifests with LF line endings are

* [Spindle](manifest.json) `ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`
* [Loom](../unison_loom/manifest.json) `e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`

In a calculation across the two laws, for each booking the complete
home journal, firing pattern, two
opening arrays, loop readings and electric closing array agree
exactly. Count each load history once. The hand signs differ at
318 of 989 firings on level 1 and 2,803 of 9,174 on level 2.
Both the free turn and the random stream for the hand differ.
The disagreement count alone cannot identify the effect of the
turn. Charges follow identical paths while these signs vary.

## 2a · What the receivers need to ask

From the same holdings after five writes, enumerate all local
paths through the observed stop. Ignore comparisons after the fifth
write. Whenever two histories first disagree in contact order,
the incoming loads agree. Their sum must be odd. Only the winner
can separate the two outcomes. Thus the indicated comparison is
necessary in number and sufficient in this instrument. Other choices
of contact might also separate them. Number writes from one and
contacts from zero. A 1 means the lower address reports more.

| Run | Later writes | Possible histories | Extra write, contact, bit | Equal-charge meetings | Survivors with one possible origin / all |
| --- | ---: | ---: | --- | ---: | ---: |
| L1-6092 | 20 | 1 | none | 5 | 0 / 1 |
| L1-7092 | 1 | 1 | none | 0 | 5 / 5 |
| L1-8092 | 13 | 1 | none | 6 | 0 / 2 |
| L1-9092 | 4 | 2 | 7, 30, 1 | 1 | 2 / 4 |
| L2-6093 | 160 | 1 | none | 27 | 0 / 2 |
| L2-7093 | 82 | 1 | none | 28 | 0 / 2 |
| L2-8093 | 61 | 2 | 66, 185, 1 | 26 | 0 / 8 |
| L2-9093 | 39 | 2 | 44, 246, 0 | 28 | 0 / 9 |

The table concerns distinct holdings at the three appointments of
every home. Votes at contacts with even totals can remain unknown.
The receivers unseal the load words after reconstruction. Every
entry agrees. A second enumeration advances candidate holdings in
the opposite order among available disjoint contacts. It gives the
same counts and replays both continuations where a tie occurs.

**The identity of a tag is a separate measurement.** On L2-6093 the
two surviving doubles end at 15 and 85. If an invisible tag may swap
at a meeting between doubles, either can descend from 118, 128, 131,
186 or 300 at the fifth close. The table counts the survivors with
only one possible starting address under this convention.

## 2a · Can the electric readings recognize the sign?

Give a move toward the lower address weight +1 and a move away
weight −1. Choose the longest uninterrupted segment for each sign
by the number of moves. Break ties by the first move in contact
order. End a segment at a meeting between like charges, even if
neither moves. No electric mean or measured hand sign selects the
segment. Use the [loop calibration](../unison_loom/BALANCE.md).
For each write let B be oriented edge by ring incidence with
each column scaled by two over ring length. Let z be twice the
imaginary triplet reading minus three times the imaginary doublet
reading, divided by five. Read
\[
 Y=C-(\mathrm{lo}+\mathrm{hi})/2+Bz
\]
from the electric closing C, openings and loops. For weights w
on n moves, the estimate and conditional variance are
\[
 \hat q=\sum_t w_t^TY_t/n,\qquad
 \operatorname{Var}(\hat q)=
 (6n+(39/25)\sum_t\|B^T w_t\|^2)/n^2.
\]
At precision 1/3, opening mean and closing contribute three each.
The two loop readings contribute \(3(2^2+3^2)/25\). Under the
specified Gaussian calibration the opening difference used for
the route is independent of the mean and of those other detector
errors. Keep all moves in the same write on the same side of the
middle move, assigning its write to the late part. Errors below
are one conditional standard deviation.

On L2-6093 a double makes 239 moves from 242 at contact 168 of
write 20 to 115 at contact 410 of write 165. The reading is
**+1.147 ± 0.166**. Before write 91 it is +1.127 ± 0.237 over
117 moves and from there +1.165 ± 0.232 over 122. The longest
vacancy segment gives −1.347 ± 0.256 over 100 moves from 127
to 132. Short segments need not resolve either sign. Across all
L1-9092 moves the vacancy reading is +0.152 ± 0.505 and the
double reading is −0.985 ± 1.304. L1-7092 has no vacancy move
after the fifth write.

## 2a · Can the receivers predict a later measurement?

Use a separate [sequential reading](../../archived_laws/unison/CHARGE_IDENTITY.md)
which has no access to later firings. Begin at the first determined
map on each history. At level 1 this gives 42 next maps and uses
77 extra comparisons to read their outcomes. At level 2 it gives
344 next maps and uses 1,101 extra comparisons. The columns give
the total saving S in squared error and the predicted separation D.
The order of partners helps even against the reversed averaging
rule with identical contacts. All three comparisons give positive
savings on each history.

| Level | Hold S / D | Uniform S / D | Reverse S / D |
| ---: | ---: | ---: | ---: |
| 1 | 220.47 / 216.63 | 36.00 / 45.69 | 45.26 / 54.69 |
| 2 | 2933.01 / 2862.93 | 576.89 / 581.51 | 747.50 / 747.24 |

The forecast concerns the whole signed map. It leaves the particular
outcome of a fresh odd comparison unpredictable. The repeated charge
coefficient can test a moving source without establishing a stable
particle species, a carried proper clock or a rest energy.

## Replay

From the repository root with both deposited record directories,

~~~sh
python -B -m model.candidate_laws.unison_spindle.charge_identity
python -B -m pytest -q model/candidate_laws/unison_spindle/test_charge_identity.py
~~~
