# Can a small rest energy follow from two ordinary exchanges?

**The lowest excess for one negative charge and two measured signs
is .0011044661 radians per matched interval on this guide.** The
same input has inertia .001790493 in chart units. Observers can
predict its rest energy from a colour experiment, before exposing
the negative charge to the clock. An independent store transfer
resolves the positive cost.

This is a finite alternative to the [v4 release](../../SPEC.md).
A second exchange at the neutral rate cancels the leading price
of the charged exchange. The surviving difference is quadratic
in the electric step. Neither an electron mass nor a target ratio
sets a control. The law supplies the exchanges, the coherent
comparisons between addresses and a choice of spin routes.
The experiment supplies the occupied reference.

| Observer comparison | Simulated interval |
|---|---|
| Colour in opposing fields, predicting the lower from its cut | .0010292 to .0011862 |
| Lower on a separate guide with ordinary fields | .0011021 to .0011069 |
| Lower with opposing fields, recovering the ordinary price | .0010972 to .0011119 |
| One patch, positive return | .0009404 to .0012712 |
| One patch, negative return | −.0012737 to −.0009427 |
| Work of adding one lower above ordinary loading | .0007762 to .0013947 |
| Work of withdrawing one lower above ordinary unloading | .0007975 to .0014159 |
| Inertia from two weak impulses | .0011205 to .0022835 |
| Inertia from three long clock comparisons | .0017872 to .0017940 |

The [readers](READINGS.md) give 99% coverage within each family
under independent simulated counts, rounded outward here. The first
two rows form one family. Preparation, common clock alignment,
calibration of the apparatus and the form of the law are fixed.
The table gives no error for these choices.

## What do A, B and the patches compare?

A [opens the double](source.py) toward the B store with the
[four collar outcomes](../internal_charge/WORK.md). Each has
probability 1/4. All four leave the lower at A, the upper parked
and the ordinary field zero after routing. Each of the 64 patches
compares its outward current with the reversed copy at its parent.
A lower in the guide adds −3 in thirds to their sum. B reports
the opposite change on transfer. The signed charge is the change
from the same occupied preparation. The other four single inputs
serve as separately supplied controls.

The inlet of each patch lies seven edges from A. Two branches
each have a near seat and a far seat. The lower can occupy any
one of them. The near and far electric bills are 8/12 and 9/12.
B has the same two prices. A terminal edge can carry an initial
field f directed inward, also repeated at B. Changing f changes
the supplied boundary condition. The half difference of the
bills for charge q in thirds is

    h(q,f) = ((f+q)²−f²)/216.

An outward crossing adds q. Every link on the common approach,
including any extra lead, cancels in h. A short sequence of
booked endpoint swaps restores intermediate holders. On a
tree the boundary condition fixes every link at the destination.
The release uses these coherent permutations with no intervening
record of a path. The apparatus assumes the ability to expose
their generators together.

B and patch (0,0,0) use [separate neutral fingers](../internal_charge/balance.py).
Both record arrival probabilities 0, 1/2, 1, 1/2, 0 at matched
counts zero through four. They identify the first quarter period
from the preparation, giving g = π/4. They match exposures by
release identifier and local count, assuming no missed intervals.
There is no comparison in seconds. Three booked cyclic address
lists of length four define the chart. The pitch response gives
the inertia with respect to those lists.

## Which charge has that price?

[Two sign comparisons](identity.py) distinguish a cheaper
imitation. Three missing colour inputs give the same cut and
spatial sign for only .000040935. Adding a neutral input changes
both signs. The [finite argument](LAW.md) proves that the cut
and both signs together require an odd net number of lowers
among the five independent inputs. Their common least excess
is attained by one stationary lower. Adding two zero-price
neutral inputs ties that reading.

The occupied guide also gives a spin reversal, an exchange sign
and motion of the same extra input. The [spin and motion tests](test_identity.py)
require the selected chart and the alternating order preparation.
The record class alone cannot select a unique particle inventory.
There is no laboratory mass calibration, derivation of the occupied
preparation or identification of this excitation with the electron.
No OpenWave grade follows.

## Where does the comparison with v4 hold?

The [second wiring](LAW.md) makes the two exchanges on disjoint
contacts. It reproduces the same frequencies with different
terminal currents. On the alternating input its extension to
registered matchings recovers every v4 amplitude after a known
common phase. Agreement fails for a moving input. On the fork
the branch transfer itself differs from the native schedule.
Neither wiring establishes preservation of all v4 records.

## Replay

From the repository root with the model test dependencies, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.paired_contacts
python -m pytest -q --pyargs model.candidate_laws.reciprocal_seam_v4.research.paired_contacts
lean model/candidate_laws/reciprocal_seam_v4/research/paired_contacts/Reading.lean
```

The [replay](__main__.py) emits JSON with both storage scans,
the failed trials, binary counts, the field survey, sign contrasts,
clock intervals and the predictions. The [Lean file](Reading.lean)
checks the integer obstruction and scalar identities. The matrix
and sampling arguments are in [the law](LAW.md) and
[the detector calculation](READINGS.md).
