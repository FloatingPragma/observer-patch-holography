# Reciprocal work on the marked X arrival

Observers book the three face crossings of the closed route from port 8 through ports 9 and 1 and back to port 8, then repeat in reverse. At each booking they record the moved load, midpoint field work and remaining energy in a carried store. At the terminal appointment they compare the completed crossing record with the original X analyzer. The same source frame, booked service masks and held sweep come from the [10M archive replay](../persistent_x_loop/README.md). The [preceding work packet](../x_loop_work/README.md) recorded field energy and separately compensated orbital-clock rotations.

## Each crossing has a field cost

The field preparation uses a unit marked load, a uniform compensating background and a supplied field step of 1/4. Rational arithmetic checks the signed incidence, Gauss comparison and midpoint work at every appointment, including the steps where the carrier stays at its port. The local premise is exactly the scaled Ampère equation with the booked hopping current. The Lean theorem `hopping_work_energy` gives the staggered field gain from that same midpoint record, and `hopping_work_energy_rest` gives zero work after a stopped crossing. [Finite hopping and work theorems](../../../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

| Archived sweep | Order | First crossing | Second crossing | Third crossing |
| --- | --- | ---: | ---: | ---: |
| 1 | Reverse | 0.316666666667 | 0.468750000000 | 0.505152283099 |
| 2 | Forward | 0.316666666667 | 0.380326340858 | 0.593575942240 |
| 1000 | Forward, held | 0.316666666667 | 0.380326340858 | 0.593575942240 |

The smallest gain is exactly 19/60 in the supplied field-energy units. An observer using only the independently calibrated three-line X clock to pay those gains would have to record four strictly descending energies. Each of its 81 four-reading histories has at least one crossing with zero or negative material debit. The shortfall at one crossing is at least 19/60 for every positive conversion between clock and field energy, even if the ordered three levels are assigned unequal gaps. The bound concerns sharp per-crossing readings using a sole clock with three accessible levels. A supplied store, kinetic energy, or additional material levels could pay the difference. [Finite order and work bounds](ReciprocalRungs.lean)

## A supplied reciprocal comparison

Charge the carried store with the measured total field work and give it four levels, one for each prefix. At a booking the two arms record a parked and a crossed load with the respective post-appointment fields. A reversible swap of the two records preserves total energy precisely when the store pays the field gain. The detector reads the swap parity and the moved load, stopping at the first refusal. Its two-arm projectors give probability 1/4 for each parity and arm when the energies match. The original dressed exchange replay supplies the independent X match or orthogonal Y rejection for each accepted parity word. Work and tag are joined on that same word and arrival. This preparation uses an auxiliary energy store neutral to the archived orbital tag and an exchange constructed to preserve the recorded total energy.

| Comparison | Full arrivals | Full arrivals with original X | Maximum interim draw from a separate controller |
| --- | ---: | ---: | ---: |
| Four paid levels | 1/8 | 1/8 | 0 |
| Store blank, all levels held constant | 0 | 0 | 0 |
| First store line detuned by 1/40 | 0 | 0 | 0 |
| Store held constant at the last booking | 0 | 0 | 0 |
| Four paid levels with orthogonal Y | 1/8 | 0 | 0 |
| Late payment, separate controller supplies interim work | 1/8 | 1/8 | 0.696993007525 forward and 0.785416666667 reverse |

The late-payment control ends with zero net controller draw on a full arrival. The per-crossing comparison still sees its interim external work. The paid four-level store closes the reciprocal additive-work premise on this prepared instrument. The archived X orbital clock supplies its three phase lines in radians per reference service. The field and auxiliary store use supplied model units. Establishing native reciprocal coupling requires an independently calibrated material energy reservoir, or a native shared interaction whose same-arrival records supply the missing work. [Exact readings and controls](receipt.json)

Run from the RER root.

```sh
python -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_hop_reciprocity
cd Lean
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_hop_reciprocity/ReciprocalRungs.lean
```
