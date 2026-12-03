# Time the same Level 202 tag with two local observers

Two local material hands timed the two alternatives of one staged stock.
At reunion the observers read a phase proportional to the difference of
their elapsed readings. The return also preserved the weak correlation with
the original partner. This is a commissioned interference experiment on a
registered source. It uses local booked exposure and an exchange energy gap.
The physical proper-time and rest-energy identification for **OW-03 remains open**.

A [follow-up on the same Level 202 booking](ATTACHMENTS.md) independently compares the slow and fast local clocks and scans the work battery from 1 to 12 units. Both checks recover the chamber fringe rates. The gateway echo and the vacuum-energy comparison each expose a separate attachment limit.

The [clock audit and corrected same-tag replay](CLOCK_AUDIT.md) connect the station readouts to the existing traveling hand. The hand now runs during the five swaps, and the receiving observer reads the same 30 programmed pulses as the station clocks. The [earlier orbital-phase replay](CARRIED_HAND.md) preserves a stored phase through those swaps and provides the parked control.

The [observer-owned clock replay](OBSERVER_READOUT.md) attaches independent clock clicks to the LDC phase detector's 17 appointments. The accepted compact branch gives 3.00393 rad per calibrated observer-clock unit, consistent with its independently measured guide-reference energy. The rest-frame test now uses the observer's own time and independent checks on the excitation's momentum and energy.

## What the observers record

The original strict formation is 1597149965–1597149967. On the subsequent
rank-2 contact, station 1597149962 was vacant. The registered write
temporarily places the same weak stock in two coherent alternatives,
one at each end of the working seam, with an unobserved route coin.
The source receipt and exact write on all 49 blank input columns are
checked by the existing interferometer. The original partner at
1597149967 stays untouched up to the final joint signs.
[Source, inverse write and native phase plate](../../row_02/reservoir_phase.py)

The comparison adds two matched local holding rails, one at each station.
A rail uses the same native internal seam primitive and a vacant spare.
Encode the original stock in its symmetric or antisymmetric two-port
mode and later undo that encoding. The isolated rail conserves the
mode throughout its exposure and the net probability current through
its edge is zero. The ordinary-service comparison uses the native quiet
return with no such dwell program. Each local hand uses the previously
calibrated port-zero two-mode gap $(5-\sqrt5)/2$. Both hands start with
the same phase convention and run in every coherent alternative,
including when its local rail is vacant. Their end records supply
elapsed exposures relative to that start. A third station records
its original weak sign. No read of the route is made until the controlled
comparison that deliberately copies it.

For a symmetric rail, the vacancy contrast contributes 8 in native
generator units. The antisymmetric rail has one additional unit of
exchange energy. Following the two holding intervals, reverse the write.
Observers record blank reunion or the complementary failure. At one
of the two read settings, the registered antipodal port word supplies
the peer-only −i reference. With probabilities $p_X,p_Y$ of reunion
in those settings, the inferred fringe is
$(2p_X-1)+i(2p_Y-1)$. A phase proportional to $t_A-t_B$ follows from
the independently checked return effect $(U_A+U_B)/2$ and its
complement. All partner signs and both hand records are included in
each bank. Local hand calibration uses the material phase convention
already tested in both Level 10 and Level 202. No shared spacetime
time coordinate enters the fit.
[Material hand comparison](../../../clocks/UNITS.md) ·
[Measured joint distributions](results.json)

## Result

At the first unequal appointment both hand estimates were within 0.002
of 0.42 and 0.22. The following simultaneous 99% bounds combine clock
and fringe sampling error on the declared calibration branch. The two
holding modes use the same timing settings and final meters.

| Contrast | Fringe (cosine, sine) | Angular rate per booked exposure |
| --- | --- | --- |
| Ordinary quiet return | (1.0000, −0.0000) | [−0.0080, +0.0079] |
| Symmetric rail | (−0.0287, +0.9996) | [7.7099, 8.3374] |
| Antisymmetric rail | (−0.2272, +0.9740) | [8.6168, 9.3110] |
| Symmetric rail with route copied | (+0.0002, −0.0001) | Fringe erased |

The rates target 0, 8 and 9 under the respective operations. The five
pairs of local exposures include equal waits, swapped waits and two
additional differences. The measured phase is flat at equal waits
and changes sign under swapping longer and shorter waits. Copying
the route gives equal bright and dark probabilities for both settings.
At the same unequal appointment, the matched X, Y and Z signs on
successful reunions give the original singlet exactly in the model.
An independent replacement has singlet fraction 1/4 under the same
reunion rate. The receipt includes the simulated sign counts and all
failed reunions, with 16,777,216 starts per setting.

A separate resonant work comparison uses a supplied battery with unit
rungs. It converts the symmetric mode to the antisymmetric mode and
reads one rung paid, with one rung returned for the reverse conversion.
It retains this result if the same energy offset is assigned to both
modes. The fringe rates and work readings agree on a one-unit gap
under this energy and exposure convention. The battery spacing and
exchange are explicit apparatus inputs. The work meter checks a
**difference** between two holding energies. Its output leaves their
common offset above physical vacuum unresolved.

## What local proper time would add

In OPH proper time is the duration on an observer's timelike history,
in that observer's own calibrated frame. One observer can time both
alternatives when it has the necessary comparisons. Two observers can
also compare their local readings using shared clock events and the
finite clock-attachment theorem. The stored hand exposures in this
experiment supply the timing comparison in a booked instrument.
Their attachment to the two physical histories of the excitation
remains a separate proposition. A native quiet return at the measured
times gives the flat control. The coupled rest-phase result needs
a rest-energy comparison against a physical vacuum for that same
excitation. Adding a common energy per load throughout one closed
apparatus interval gives identical observer records. The controlled
holding rates above are relative to the instrument's unactivated
rail. [Proper-time phase theorem](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) ·
[Independent native energy identifiability audit](../../row_02/native_mass_identifiability/README.md)

## Replay

From the RER root, use the project Python environment.

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.local_clock_fringe.measure --verify
```
