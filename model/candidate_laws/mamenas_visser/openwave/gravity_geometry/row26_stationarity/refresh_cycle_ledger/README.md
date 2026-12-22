# Reciprocal comparison records, reset credits and bath heat

The native controller forms a temporary comparison mask, uses its negative count to turn the material, and commits the full bits to the addressed observation bank. The Python replay writes each bank at its own sweep and contact. The CPU kernel returns the mask from the comparison and writes it into one or both endpoint banks. The stored histories retain the comparison bits. A controller supply reading, a working-memory energy level and a bath reading have no output in these source interfaces. [Formation replay](../../../../../../experiments/mamenas_visser_formation/dynamic_slice.py) · [CPU controller](../../../../../../experiments/mamenas_visser_formation/lss202_cpu/kernel.cpp) · [Design](DESIGN.md)

## Read both sides of a complete cycle

On the level-202 wide cut, the original load and the correct separately addressed reciprocal copy agree on all **27,648** gateway words. On the commissioned two-gap memory, the correct copy clears the working bits and returns all **92,215** occupied rungs to the supply. Net work over write and reset is zero in that completion. Routing the same cleared rungs to a bath leaves the same blank and the same observer tapes. In that completion net input work equals the bath heat. Reusing the previous appointment's copy leaves a nonblank result on **26,688 of 27,072** attempts. The work and heat books then include the residual energy and the new bits the incorrect toggle has purchased.

Using the two authenticated level-13 endpoint records clears all four comparison bits at both sampled dates on 300 links. Using the complete byte as if it were a shared record leaves residues on 214 and 252 links, because the upper four bits are the corresponding observer's local detector outcomes. [Archived excerpts and controller work histories](records.json.gz) · [Bit ledger and work identifiability theorem](RefreshCycle.lean)

Even with the full negative count retained, **571,506 of 617,520** private level-202 words admit multiple energies for the separately calibrated two-gap memory. On the first center sweep, exchanging a negative and a positive at positions of opposite gap class changes the native internal byte 228 to 226 at the same count. Under that eligible replay every other recorded comparison and detector bit stays fixed for four sweeps. At the unstrained standards the two words cost 10/32 and 11/32 in chart energy units. This supplies a matched witness that the native turn count and the later detector histories alone cannot identify the full positional work. The comparison depends on the declared bit-gap difference.

## Join work to independently ranged strain

Two clocks at each station book both directions of each fixture edge and compare the four held diagonals with the reconstructed lengths. Separate phase readings resolve the two bit gaps on each arm. The work calculation uses the same reciprocal observer tape throughout. Over the ±1/32 dilation the dump completion gives a controller contribution to the work secant between **−0.09377 and −0.08072** in chart energy per word per cubic ruler unit, with the sign defined as minus the net work difference divided by the volume difference. The restoring completion gives zero. On the compensated fixture the volume is unchanged and both clocks' intervals include zero volume difference. The dump work rises by **[0.01604, 0.01653]** chart energy units per word. Returning the rungs gives zero work difference. The dependence of the gaps on the first fixture edge is supplied and independently calibrated.

The record premise for recovering every bit is established on these addressed comparisons. With the calibrated working gaps and the observed destination of the released rungs, the finite ledger yields the complete cycle work for each commissioned instrument. The native pressure premise requires the actual controller's work and heat readings on independently ranged proper geometry. OW-26 remains Open. [Finite energy balance](RefreshCycle.lean) · [Independent receipt decoder](verify.py)

From the repository root.

~~~sh
.venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.refresh_cycle_ledger
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/refresh_cycle_ledger/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/refresh_cycle_ledger/RefreshCycle.lean)
~~~

Pass `--archive` with the registered formation directory to verify the level-13 excerpts against the USB data.
