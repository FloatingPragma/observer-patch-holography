# Can charge flow predict the work of a second push?

**Yes, on a prepared three-receiver guide.** A measures how
much extra charge crosses and B reads its signed current.
Before measuring a rest phase they can predict the extra
work of a different impulse. C measures that work against
a parked lower. D uses the same two instruments to predict
where a charge launched at one holder will arrive.

| Initial tip fields | Rest from motion | Rest from C's clock | Predicted recoil | Recoil from C's clock |
| --- | ---: | ---: | ---: | ---: |
| 0, −3 | .007490 to .007707 | .00759143 to .00759171 | .004633 to .004717 | .00467711 to .00467766 |
| −1, −2 | .002566 to .002663 | .00261058 to .00261086 | .007336 to .007409 | .00737456 to .00737511 |

These are rounded simulated readings in radians per matched
receiver count. Each of the current, clock, colour calibration
and local detection families has a simultaneous 99% count
bound. The joint bound across the four families is at least
96%. The [count rules](READERS.md) keep sampling error separate
from preparation errors and assumptions about the apparatus.

An [independent launch](READERS.md#start-at-one-sharp-slot)
selects the same spatial pair by release times and a return flag.
It accepts about four to five inputs in ten thousand.
The change in starting fields lowers the rest reading and
**increases** the work of the same gradual push. The controller
work difference gives .00467739 and .00737483. On the local
launch all 144 terminal rates meet the [predictions](LOCAL.md).
Both tests use the same charged input and the same contact gain.

## What changes in the executable?

* **1 · Substrate.** The [two electric tails](CONTACTS.md)
  change their field bills by opposite amounts. Ten sign
  comparisons have nonnegative work. Their differences from
  a parked stock couple the [charged return](../charged_tip/README.md)
  to translations along three axes. The spatial transfer uses
  the [occupied exchange](../turn_pairs/OCCUPATION.md).
  The dispersion relation follows from this design.
* **2a · Observer measurements.** A and B book a uniform
  impulse. They keep separate counts for the occupied reference
  and for one additional lower. C parks, adds or withdraws one
  lower and interferes the two paths. D and two neighbours
  resolve each of two terminal signs after switching a local
  electric load. All readers keep both spatial half-turn flags.
* **2b · Shared records.** The observers agree on the preparation,
  receiver labels, outward charge changes, terminal flags and
  the number of calibrated visits separating operations. The
  travelling experiment covers one periodic row of three
  receivers. The three-axis identity holds for the stated
  translation rule. Neither result reconstructs a spatial
  metric or a laboratory second.

The [ordinary guide](../charged_tip/GUIDE.md) changes the
activation work when only the home moves. Carrying the whole
return makes the holders blind to the activation price.
Here a transfer changes terminal sign. It probes the difference
between two electric responses. Removing the occupied exchange
sign changes one measured distribution by .8573 in total
variation while leaving its filled reference unchanged.

## Limits on a particle identification

This is an experimental alternative to [v4](../../SPEC.md).
An ordinary lower crosses a bare link with probability .499698
in one count. Substituting the active contact gives .169484.
The rule cannot replace every bare exchange and retain those
predictions. The guide requires coherent routing, supplied
terminal fields, a filled reference and calibrated controls.
A prepared local launch does not show that an uncommanded
repair produces or selects that excitation.

The charge, doublet, controlled exchange and recoil characterize
the lower on this guide. A change to the reference can shift
the single-charge price without changing a fixed-inventory
arrival. The calculations supply neither a laboratory mass
nor an independent correspondence with an electron. They
change no registered score or OpenWave result.

## Replay

From the repository root with the v4 test dependencies run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.opposed_tips
python -m pytest --pyargs model.candidate_laws.reciprocal_seam_v4.research.opposed_tips
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/opposed_tips/Reading.lean
```

The [replay](__main__.py) emits the rates, seeds, counts,
preparation losses, work and controls as JSON. The
[Lean proofs](Reading.lean) cover the scalar identities.
The finite operator arguments and numerical comparisons
are given separately.
